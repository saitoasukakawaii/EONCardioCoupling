#include <eoncardiocoupling/full_field.hpp>
#include <exception>
#include <set>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#ifdef EON_COUPLING_HAS_PETSC
#include "petsc_solver.hpp"
#endif

namespace eon::cardio::coupling {
namespace {
bool positive(double x){return std::isfinite(x)&&x>0.;}
void check_scale(const Vector& x,std::size_t n){
    if(x.size()!=n)throw std::invalid_argument("Full-field scale shape");
    for(double v:x)if(!positive(v))throw std::invalid_argument("Invalid full-field scale");
}
}
namespace linearization {
Vector FullFieldOperator::gather(std::size_t k,const Vector& p)const{
    Vector x;for(auto j:map_[k])x.push_back(p[j]);return x;
}
void FullFieldOperator::scatter(std::size_t k,const Vector& x,Vector& p)const{
    for(std::size_t i=0;i<x.size();++i)p[map_[k][i]]+=x[i];
}
void FullFieldOperator::check(const Vector& x)const{
    if(x.size()!=size())throw std::invalid_argument("Full-field vector shape");
    finite_vector(x,"Nonfinite full-field vector");
}
FullFieldOperator::FullFieldOperator(std::vector<DomainActions> domains,
    std::vector<std::vector<std::size_t>> map,std::size_t junctions,
    const std::vector<FullFieldInitial>& scales,double pressure_scale,double volume_scale):
    domains_(std::move(domains)),map_(std::move(map)),offsets_{0},junctions_(junctions){
    if(!junctions||domains_.empty()||domains_.size()!=map_.size()||scales.size()!=domains_.size()||
       !positive(pressure_scale)||!positive(volume_scale))
        throw std::invalid_argument("Invalid full-field topology or units");
    std::vector<std::size_t> degree(junctions);
    Vector junction(junctions);
    for(std::size_t k=0;k<domains_.size();++k){
        const auto& d=domains_[k];const auto n=d.residual.size(),m=d.volume.size();
        if(!m||map_[k].size()!=m||!d.A||!d.B||!d.C||!d.D||scales[k].state.size()!=n)
            throw std::invalid_argument("Invalid full-field domain actions");
        finite_vector(d.residual,"Nonfinite internal residual");
        finite_vector(d.volume,"Nonfinite port exchange");
        check_scale(scales[k].variable_scale,n);check_scale(scales[k].residual_scale,n);
        if(n>std::numeric_limits<std::size_t>::max()-offsets_.back())
            throw std::invalid_argument("Full-field layout overflow");
        offsets_.push_back(offsets_.back()+n);
        columns_.insert(columns_.end(),scales[k].variable_scale.begin(),scales[k].variable_scale.end());
        rows_.insert(rows_.end(),scales[k].residual_scale.begin(),scales[k].residual_scale.end());
        residual_.insert(residual_.end(),d.residual.begin(),d.residual.end());
        for(auto j:map_[k]){if(j>=junctions)throw std::invalid_argument("Full-field port out of range");++degree[j];}
        scatter(k,d.volume,junction);
    }
    if(!state_size())throw std::invalid_argument("Full-field solve needs internal unknowns");
    for(auto d:degree)if(d<2)throw std::invalid_argument("Full-field junction needs at least two ports");
    columns_.insert(columns_.end(),junctions,pressure_scale);
    rows_.insert(rows_.end(),junctions,volume_scale);
    residual_.insert(residual_.end(),junction.begin(),junction.end());
    for(std::size_t i=0;i<size();++i)residual_[i]/=rows_[i];
    finite_vector(residual_,"Nonfinite scaled full-field residual");
}
NewtonCorrection FullFieldOperator::correction(const Vector& z)const{
    check(z);Vector x=z;
    for(std::size_t i=0;i<size();++i)x[i]*=columns_[i];
    finite_vector(x,"Nonfinite physical full-field correction");
    NewtonCorrection out;
    for(std::size_t k=0;k<domains_.size();++k)
        out.state.emplace_back(x.begin()+offsets_[k],x.begin()+offsets_[k+1]);
    out.pressure_pa.assign(x.begin()+state_size(),x.end());return out;
}
Vector FullFieldOperator::apply(const Vector& z)const{
    const auto x=correction(z);
    Vector y(size()),junction(junctions_);
    for(std::size_t k=0;k<domains_.size();++k){
        const auto& d=domains_[k];const auto n=d.residual.size(),m=d.volume.size();
        const auto p=gather(k,x.pressure_pa);
        auto a=checked_action(d.A,x.state[k],n,"Invalid F_x action");
        const auto b=checked_action(d.B,p,n,"Invalid F_p action");
        for(std::size_t i=0;i<n;++i)y[offsets_[k]+i]=a[i]+b[i];
        auto c=checked_action(d.C,x.state[k],m,"Invalid V_x action");
        const auto e=checked_action(d.D,p,m,"Invalid V_p action");
        for(std::size_t i=0;i<m;++i)c[i]+=e[i];
        scatter(k,c,junction);
    }
    std::copy(junction.begin(),junction.end(),y.begin()+state_size());
    for(std::size_t i=0;i<size();++i)y[i]/=rows_[i];
    finite_vector(y,"Nonfinite full-field action");return y;
}
LinearAction FullFieldOperator::block_preconditioner(std::size_t max_junctions)const{
    if(!max_junctions||max_junctions>1024||junctions_>max_junctions)
        throw std::invalid_argument("Full-field dense Schur PC bound exceeded");
    Matrix S(junctions_,Vector(junctions_));
    for(std::size_t k=0;k<domains_.size();++k){
        const auto& d=domains_[k];const auto n=d.residual.size(),m=d.volume.size();
        if(!d.solve_A)throw std::invalid_argument("Full-field block PC needs local inverse action");
        for(std::size_t j=0;j<m;++j){
            Vector e(m);e[j]=1.;
            const auto b=checked_action(d.B,e,n,"Invalid PC B action");
            // Approximate inverse is allowed ONLY in the PC.
            const auto v=checked_action(d.solve_A,b,n,"Invalid PC inverse action");
            const auto c=checked_action(d.C,v,m,"Invalid PC C action");
            const auto q=checked_action(d.D,e,m,"Invalid PC D action");
            for(std::size_t i=0;i<m;++i)S[map_[k][i]][map_[k][j]]+=q[i]-c[i];
        }
    }
    auto factor=std::make_shared<const DenseFactor>(std::move(S));
    return [this,factor](const Vector& rhs){
        check(rhs);Vector b=rhs;
        for(std::size_t i=0;i<size();++i)b[i]*=rows_[i];
        finite_vector(b,"Nonfinite physical PC RHS");
        Vector p(b.begin()+state_size(),b.end());
        std::vector<Vector> offset;
        for(std::size_t k=0;k<domains_.size();++k){
            const auto& d=domains_[k];
            const Vector x(b.begin()+offsets_[k],b.begin()+offsets_[k+1]);
            offset.push_back(checked_action(d.solve_A,x,x.size(),"Invalid PC state response"));
            auto c=checked_action(d.C,offset.back(),d.volume.size(),"Invalid PC exchange");
            for(auto& v:c)v=-v;scatter(k,c,p);
        }
        p=factor->solve(std::move(p));Vector out;
        for(std::size_t k=0;k<domains_.size();++k){
            const auto& d=domains_[k];
            const auto b=checked_action(d.B,gather(k,p),d.residual.size(),"Invalid PC B action");
            const auto x=checked_action(d.solve_A,b,b.size(),"Invalid PC state inverse");
            for(std::size_t i=0;i<x.size();++i)out.push_back(offset[k][i]-x[i]);
        }
        out.insert(out.end(),p.begin(),p.end());
        for(std::size_t i=0;i<size();++i)out[i]/=columns_[i];
        finite_vector(out,"Nonfinite scaled PC output");return out;
    };
}
#ifdef EON_COUPLING_HAS_PETSC
namespace {
using detail::petsc_check;
struct Shell {
    LinearAction action;std::size_t n=0,calls=0;std::exception_ptr failure;
};
PetscErrorCode dispatch(Shell* ctx,Vec in,Vec out)noexcept{
    if(!ctx)return PETSC_ERR_ARG_NULL;
    try{
        ++ctx->calls;Vector x(ctx->n);
        const PetscScalar* a=nullptr;petsc_check(VecGetArrayRead(in,&a),"VecGetArrayRead full");
        std::copy_n(a,x.size(),x.begin());
        petsc_check(VecRestoreArrayRead(in,&a),"VecRestoreArrayRead full");
        const auto y=checked_action(ctx->action,x,x.size(),"Invalid full-field shell output");
        PetscScalar* b=nullptr;petsc_check(VecGetArray(out,&b),"VecGetArray full");
        std::copy(y.begin(),y.end(),b);
        petsc_check(VecRestoreArray(out,&b),"VecRestoreArray full");return 0;
    }catch(...){if(!ctx->failure)ctx->failure=std::current_exception();return PETSC_ERR_LIB;}
}
PetscErrorCode mult(Mat mat,Vec in,Vec out)noexcept{
    void* ptr=nullptr;auto err=MatShellGetContext(mat,&ptr);if(err)return err;
    return dispatch(static_cast<Shell*>(ptr),in,out);
}
PetscErrorCode pc_apply(PC pc,Vec in,Vec out)noexcept{
    void* ptr=nullptr;auto err=PCShellGetContext(pc,&ptr);if(err)return err;
    return dispatch(static_cast<Shell*>(ptr),in,out);
}
}
#endif
FullFieldLinearResult solve_full_field(const FullFieldOperator& op,const FullFieldLinearOptions& o){
    if(!positive(o.relative_tol)||o.relative_tol>=1.||!std::isfinite(o.absolute_tol)||o.absolute_tol<0.||
       !o.restart||!o.max_iterations||(o.method!=FullFieldLinearSolver::dense_reference&&
       o.method!=FullFieldLinearSolver::petsc_fgmres))
        throw std::invalid_argument("Invalid full-field linear controls");
    Vector b=op.residual();for(auto& v:b)v=-v;
    FullFieldLinearResult r;const auto n=op.size();
    if(o.method==FullFieldLinearSolver::dense_reference){
        if(o.block_pc||!o.dense_limit||o.dense_limit>4096||n>o.dense_limit)
            throw std::invalid_argument("Full-field dense reference limit or PC");
        Matrix a(n,Vector(n));
        for(std::size_t j=0;j<n;++j){
            Vector e(n);e[j]=1.;const auto y=op.apply(e);++r.matvecs;
            for(std::size_t i=0;i<n;++i)a[i][j]=y[i];
        }
        r.direction=DenseFactor(std::move(a)).solve(b);r.iterations=1;
    }else{
#ifdef EON_COUPLING_HAS_PETSC
        detail::require_petsc();const auto count=detail::petsc_index(n);
        Shell mat{[&](const Vector& x){return op.apply(x);},n,0,{}},pcctx{{},n,0,{}};
        if(o.block_pc)pcctx.action=op.block_preconditioner(o.pc_junction_limit);
        detail::PetscSolveObjects z;
        petsc_check(MatCreateShell(PETSC_COMM_SELF,count,count,count,count,&mat,&z.A),"MatCreateShell full");
        petsc_check(MatShellSetOperation(z.A,MATOP_MULT,reinterpret_cast<void(*)(void)>(mult)),"MatShellSetOperation full");
        petsc_check(VecCreateSeq(PETSC_COMM_SELF,count,&z.b),"VecCreateSeq full");
        petsc_check(VecDuplicate(z.b,&z.x),"VecDuplicate full");
        PetscScalar* a=nullptr;petsc_check(VecGetArray(z.b,&a),"VecGetArray RHS");
        std::copy(b.begin(),b.end(),a);petsc_check(VecRestoreArray(z.b,&a),"VecRestoreArray RHS");
        petsc_check(VecSet(z.x,0.),"VecSet full");
        petsc_check(KSPCreate(PETSC_COMM_SELF,&z.ksp),"KSPCreate full");
        petsc_check(KSPSetOperators(z.ksp,z.A,z.A),"KSPSetOperators full");
        petsc_check(KSPSetType(z.ksp,KSPFGMRES),"KSPSetType full");
        petsc_check(KSPGMRESSetRestart(z.ksp,detail::petsc_index(std::min(n,o.restart))),"KSPGMRESSetRestart full");
        PC pc=nullptr;petsc_check(KSPGetPC(z.ksp,&pc),"KSPGetPC full");
        if(o.block_pc){
            petsc_check(PCSetType(pc,PCSHELL),"PCSetType full");
            petsc_check(PCShellSetContext(pc,&pcctx),"PCShellSetContext full");
            petsc_check(PCShellSetApply(pc,pc_apply),"PCShellSetApply full");
        }else petsc_check(PCSetType(pc,PCNONE),"PCSetType none");
        petsc_check(KSPSetPCSide(z.ksp,PC_RIGHT),"KSPSetPCSide full");
        petsc_check(KSPSetNormType(z.ksp,KSP_NORM_UNPRECONDITIONED),"KSPSetNormType full");
        petsc_check(KSPSetTolerances(z.ksp,o.relative_tol,o.absolute_tol,PETSC_DEFAULT,
            detail::petsc_index(o.max_iterations)),"KSPSetTolerances full");
        const auto err=KSPSolve(z.ksp,z.b,z.x);
        if(mat.failure)std::rethrow_exception(mat.failure);
        if(pcctx.failure)std::rethrow_exception(pcctx.failure);
        petsc_check(err,"KSPSolve full");
        KSPConvergedReason reason;PetscInt it=0;
        petsc_check(KSPGetConvergedReason(z.ksp,&reason),"KSPGetConvergedReason full");
        petsc_check(KSPGetIterationNumber(z.ksp,&it),"KSPGetIterationNumber full");
        if(reason<=0||it<0)throw TrialFailure("Full-field FGMRES divergence");
        r.direction.resize(n);const PetscScalar* x=nullptr;
        petsc_check(VecGetArrayRead(z.x,&x),"VecGetArrayRead full");
        std::copy_n(x,n,r.direction.begin());petsc_check(VecRestoreArrayRead(z.x,&x),"VecRestoreArrayRead full");
        r.iterations=static_cast<std::size_t>(it);r.matvecs=mat.calls;r.pc_applications=pcctx.calls;
#else
        throw std::invalid_argument("Full-field PETSc requires PETSc build");
#endif
    }
    auto residual=op.apply(r.direction);++r.matvecs;
    for(std::size_t i=0;i<n;++i)residual[i]-=b[i];
    r.true_residual=action_norm(residual);
    const double limit=std::max(o.absolute_tol,o.relative_tol*action_norm(b));
    if(!std::isfinite(limit)||r.true_residual>limit)throw TrialFailure("Full-field true linear residual above tolerance");
    return r;
}
}
FullFieldCoupler::FullFieldCoupler(std::vector<std::unique_ptr<Model>> models,
    std::vector<Junction> junctions,double time):models_(std::move(models)),junctions_(junctions),time_(time){
    if(models_.empty()||junctions.empty()||!std::isfinite(time_)||time_<0.)
        throw std::invalid_argument("Invalid full-field coupling topology/clock");
    for(const auto& m:models_){
        if(!m||!dynamic_cast<const FullFieldModel*>(m.get())||!m->port_count())
            throw std::invalid_argument("Backend does not expose full-field equations");
        m->validate_checkpoint_time(time_);
        map_.emplace_back(m->port_count(),junctions.size());
    }
    std::set<std::string> names;
    for(std::size_t j=0;j<junctions.size();++j){
        const auto& x=junctions[j];
        if(x.name.empty()||!names.insert(x.name).second||x.ports.size()<2||!std::isfinite(x.initial_pressure_pa))
            throw std::invalid_argument("Invalid full-field junction");
        pressure_.push_back(x.initial_pressure_pa);
        for(const auto& p:x.ports){
            if(p.model>=map_.size()||p.port>=map_[p.model].size()||map_[p.model][p.port]!=junctions.size())
                throw std::invalid_argument("Invalid or repeated full-field port");
            map_[p.model][p.port]=j;
        }
    }
    for(const auto& m:map_)for(auto j:m)if(j==junctions.size())
        throw std::invalid_argument("Unmapped full-field port");
}
FullFieldReport FullFieldCoupler::step(double h,const FullFieldOptions& o){
    namespace li=linearization;
    const double end=time_+h;
    if(!positive(h)||!std::isfinite(end)||end<=time_||!positive(o.internal_tol)||!positive(o.abs_flow_tol)||
       !std::isfinite(o.rel_flow_tol)||o.rel_flow_tol<0.||!positive(o.pressure_scale_pa)||
       !positive(o.flow_scale_m3_s)||!o.max_iterations||!o.max_backtracks||
       (o.waveform!=Waveform::held&&o.waveform!=Waveform::linear))
        throw std::invalid_argument("Invalid full-field Newton controls");
    h=end-time_;const double vs=h*o.flow_scale_m3_s,atol=h*o.abs_flow_tol;
    if(!positive(vs)||!positive(atol))throw std::invalid_argument("Invalid full-field volume scale");
    std::vector<FullFieldInitial> scales;std::vector<Vector> state;
    for(const auto& m:models_){
        auto a=static_cast<const FullFieldModel&>(*m).field_initial(time_,h);
        check_scale(a.variable_scale,a.state.size());check_scale(a.residual_scale,a.state.size());
        li::finite_vector(a.state,"Nonfinite full-field guess");state.push_back(a.state);scales.push_back(std::move(a));
    }
    Vector p=pressure_;
    auto wave=[&](std::size_t k,const Vector& pp){
        Vector a,b;for(auto j:map_[k]){a.push_back(o.waveform==Waveform::held?pp[j]:pressure_[j]);b.push_back(pp[j]);}
        return PressureWaveform{std::move(a),std::move(b),o.waveform};
    };
    struct Evaluation{
        std::unique_ptr<li::FullFieldOperator> op;
        std::vector<Vector> v;
        Vector balance;
        double merit=0.,internal=0.;
        bool accepted=false;
    };
    FullFieldReport report;report.start_s=time_;report.end_s=end;
    auto evaluate=[&](const std::vector<Vector>& x,const Vector& pp){
        ++report.evaluations;Evaluation e;std::vector<li::DomainActions> blocks;
        e.balance.assign(pp.size(),0.);Vector magnitude(pp.size());e.accepted=true;
        li::finite_vector(pp,"Nonfinite full-field pressure");
        for(std::size_t k=0;k<models_.size();++k){
            li::finite_vector(x[k],"Nonfinite full-field candidate");
            auto d=static_cast<const FullFieldModel&>(*models_[k]).field_linearization(time_,h,x[k],wave(k,pp));
            if(d.residual.size()!=x[k].size()||d.volume.size()!=map_[k].size())
                throw std::logic_error("Full-field backend equation shape changed");
            for(std::size_t i=0;i<d.residual.size();++i)
                e.internal=std::max(e.internal,std::abs(d.residual[i]/scales[k].residual_scale[i]));
            for(std::size_t i=0;i<d.volume.size();++i){
                const auto j=map_[k][i];e.balance[j]+=d.volume[i];magnitude[j]+=std::abs(d.volume[i]);
            }
            e.v.push_back(d.volume);blocks.push_back(std::move(d));
        }
        e.op=std::make_unique<li::FullFieldOperator>(std::move(blocks),map_,pp.size(),scales,o.pressure_scale_pa,vs);
        e.merit=li::action_norm(e.op->residual());e.accepted=e.internal<=o.internal_tol;
        for(std::size_t j=0;j<pp.size();++j){
            const double tol=atol+o.rel_flow_tol*magnitude[j];
            if(!std::isfinite(tol)||!std::isfinite(e.balance[j]))throw TrialFailure("Nonfinite full-field balance");
            e.accepted=e.accepted&&std::abs(e.balance[j])<=tol;
        }
        return e;
    };
    auto e=evaluate(state,p);
    for(std::size_t iter=0;;++iter){
        if(e.accepted){
            std::vector<std::unique_ptr<Model>> accepted;
            std::vector<Vector> committed_volume;
            Vector committed_balance(p.size(),0.),committed_magnitude(p.size(),0.);
            for(std::size_t k=0;k<models_.size();++k){
                auto copy=models_[k]->clone();auto* full=dynamic_cast<FullFieldModel*>(copy.get());
                if(!full||full->port_count()!=map_[k].size())throw std::logic_error("Full-field clone contract");
                const auto v=full->accept_field(time_,h,state[k],wave(k,p));
                if(v.size()!=e.v[k].size())throw std::logic_error("Full-field accepted exchange shape");
                for(std::size_t j=0;j<v.size();++j){
                    if(!std::isfinite(v[j])||std::abs(v[j]-e.v[k][j])>1e-16+1e-10*std::abs(e.v[k][j]))
                        throw TrialFailure("Full-field accepted exchange differs from residual");
                    const auto junction=map_[k][j];
                    committed_balance[junction]+=v[j];
                    committed_magnitude[junction]+=std::abs(v[j]);
                }
                full->validate_checkpoint_time(end);
                committed_volume.push_back(v);accepted.push_back(std::move(copy));
            }
            // Per-port agreement with the trial residual alone does not imply
            // conservation at the requested junction tolerance. Audit the
            // actual accepted-clone ledger before modifying the owned state.
            for(std::size_t j=0;j<p.size();++j){
                const double tol=atol+o.rel_flow_tol*committed_magnitude[j];
                if(!std::isfinite(committed_magnitude[j])||!std::isfinite(tol)||
                   !std::isfinite(committed_balance[j])||std::abs(committed_balance[j])>tol)
                    throw TrialFailure("Full-field committed junction balance above tolerance");
            }
            report.pressure_pa=p;report.field_state=state;
            report.inward_volume_m3=std::move(committed_volume);
            report.junction_volume_residual_m3=std::move(committed_balance);
            report.max_scaled_internal_residual=e.internal;
            report.newton_iterations=iter;
            models_.swap(accepted);pressure_.swap(p);time_=end;return report;
        }
        if(iter>=o.max_iterations)throw TrialFailure("Full-field Newton iteration limit");
        const auto r=li::solve_full_field(*e.op,o.linear);
        report.linear_iterations+=r.iterations;report.matvecs+=r.matvecs;
        report.pc_applications+=r.pc_applications;report.linear_true_residuals.push_back(r.true_residual);
        report.linear_rhs_norms.push_back(e.merit);
        const auto d=e.op->correction(r.direction);
        bool accepted=false;double alpha=1.;
        for(std::size_t k=0;k<o.max_backtracks;++k,alpha*=.5){
            auto x=state;auto q=p;
            for(std::size_t i=0;i<x.size();++i)for(std::size_t j=0;j<x[i].size();++j)x[i][j]+=alpha*d.state[i][j];
            for(std::size_t j=0;j<q.size();++j)q[j]+=alpha*d.pressure_pa[j];
            try{
                auto next=evaluate(x,q);
                if(next.accepted||next.merit<e.merit*(1.-1e-4*alpha)){
                    state.swap(x);p.swap(q);e=std::move(next);accepted=true;break;
                }
            }catch(const TrialFailure&){}
        }
        if(!accepted)throw TrialFailure("Full-field Newton line search failed");
    }
}

FullFieldReport FullFieldCoupler::step_with_retry(double h,double min_h,
    const FullFieldOptions& o,std::size_t max_retries){
    if(!positive(h)||!positive(min_h)||min_h>h)
        throw std::invalid_argument("Invalid full-field retry interval bounds");
    for(std::size_t k=0;;++k){
        try{
            auto report=step(h,o);report.rejected_steps=k;return report;
        }catch(const TrialFailure&){
            if(k>=max_retries||h<=min_h)throw;
            h=std::max(min_h,h*.5);
        }
    }
}
FullFieldReport FullFieldCoupler::step_adaptive(double h,double min_h,
    const FullFieldOptions& o,const FullFieldAdaptiveOptions& a){
    auto nonnegative=[](double x){return std::isfinite(x)&&x>=0.;};
    if(!positive(h)||!positive(min_h)||min_h>h||!positive(a.pressure_abs_pa)||
       !positive(a.volume_abs_m3)||!positive(a.field_abs_scaled)||
       !nonnegative(a.pressure_rel)||!nonnegative(a.volume_rel)||!nonnegative(a.field_rel))
        throw std::invalid_argument("Invalid full-field adaptive controls");
    auto observed=[](const Model& m){
        const auto& full=dynamic_cast<const FullFieldModel&>(m);
        auto f=full.accepted_error_state();
        if(f.values.empty()||f.values.size()!=f.scale.size())
            throw std::invalid_argument("Invalid full-field error state shape");
        check_scale(f.scale,f.values.size());
        linearization::finite_vector(f.values,"Nonfinite full-field error state");
        return f;
    };
    std::vector<FullFieldErrorState> initial;
    for(const auto& m:models_)initial.push_back(observed(*m));
    auto compare=[](double x,double y,double at,double rt){
        const double denominator=at+rt*std::max(std::abs(x),std::abs(y));
        const double e=std::abs(x-y)/denominator;
        if(!positive(denominator)||!std::isfinite(e))throw TrialFailure("Nonfinite full-field error estimate");
        return e;
    };
    for(std::size_t k=0;;++k){
        try{
            const double end=time_+h,mid=time_+(end-time_)*.5;
            if(!std::isfinite(end)||mid<=time_||mid>=end)
                throw TrialFailure("Unrepresentable full-field adaptive half step");
            auto coarse=clone(),fine=clone();
            const auto r=coarse.step(end-time_,o);
            const auto f=fine.step(mid-time_,o);
            auto g=fine.step(end-fine.time_s(),o);
            if(r.end_s!=end||f.end_s!=mid||g.end_s!=end)
                throw TrialFailure("Full-field adaptive clock mismatch");
            for(std::size_t j=0;j<pressure_.size();++j)
                g.estimated_pressure_error=std::max(g.estimated_pressure_error,
                    compare(r.pressure_pa[j],g.pressure_pa[j],a.pressure_abs_pa,a.pressure_rel));
            Vector balance(pressure_.size()),magnitude(pressure_.size());
            for(std::size_t i=0;i<models_.size();++i){
                const auto c=observed(coarse.model(i)),d=observed(fine.model(i));
                if(c.values.size()!=initial[i].values.size()||d.values.size()!=initial[i].values.size())
                    throw std::invalid_argument("Full-field endpoint layout changed");
                for(std::size_t j=0;j<c.values.size();++j)
                    g.estimated_field_error=std::max(g.estimated_field_error,
                        compare(c.values[j]/initial[i].scale[j],d.values[j]/initial[i].scale[j],
                                a.field_abs_scaled,a.field_rel));
                for(std::size_t j=0;j<map_[i].size();++j){
                    auto& v=g.inward_volume_m3[i][j];v+=f.inward_volume_m3[i][j];
                    g.estimated_volume_error=std::max(g.estimated_volume_error,
                        compare(r.inward_volume_m3[i][j],v,a.volume_abs_m3,a.volume_rel));
                    balance[map_[i][j]]+=v;magnitude[map_[i][j]]+=std::abs(v);
                }
            }
            if(std::max({g.estimated_pressure_error,g.estimated_volume_error,g.estimated_field_error})>1.)
                throw TrialFailure("Full-field adaptive error above tolerance");
            for(std::size_t j=0;j<balance.size();++j){
                const double tol=(end-time_)*o.abs_flow_tol+o.rel_flow_tol*magnitude[j];
                if(!std::isfinite(tol)||!std::isfinite(balance[j])||std::abs(balance[j])>tol)
                    throw TrialFailure("Full-field adaptive committed junction balance above tolerance");
            }
            g.junction_volume_residual_m3=std::move(balance);
            g.start_s=time_;g.midpoint_s=mid;g.adaptive=true;g.rejected_steps=k;
            g.first_half_field_state=f.field_state;
            g.max_scaled_internal_residual=std::max(f.max_scaled_internal_residual,g.max_scaled_internal_residual);
            g.newton_iterations+=r.newton_iterations+f.newton_iterations;
            g.evaluations+=r.evaluations+f.evaluations;
            g.linear_iterations+=r.linear_iterations+f.linear_iterations;
            g.matvecs+=r.matvecs+f.matvecs;g.pc_applications+=r.pc_applications+f.pc_applications;
            Vector residuals=r.linear_true_residuals;
            residuals.insert(residuals.end(),f.linear_true_residuals.begin(),f.linear_true_residuals.end());
            residuals.insert(residuals.end(),g.linear_true_residuals.begin(),g.linear_true_residuals.end());
            g.linear_true_residuals.swap(residuals);
            Vector rhs=r.linear_rhs_norms;
            rhs.insert(rhs.end(),f.linear_rhs_norms.begin(),f.linear_rhs_norms.end());
            rhs.insert(rhs.end(),g.linear_rhs_norms.begin(),g.linear_rhs_norms.end());
            g.linear_rhs_norms.swap(rhs);
            models_.swap(fine.models_);pressure_.swap(fine.pressure_);time_=fine.time_;
            return g;
        }catch(const TrialFailure&){
            if(k>=a.max_retries||h<=min_h)throw;
            h=std::max(min_h,h*.5);
        }
    }
}
FullFieldCoupler FullFieldCoupler::clone()const{
    std::vector<std::unique_ptr<Model>> models;models.reserve(models_.size());
    for(std::size_t k=0;k<models_.size();++k){
        auto m=models_[k]->clone();
        if(!m||!dynamic_cast<const FullFieldModel*>(m.get())||m->port_count()!=map_[k].size())
            throw std::logic_error("Full-field clone contract");
        models.push_back(std::move(m));
    }
    auto junctions=junctions_;
    for(std::size_t j=0;j<junctions.size();++j)junctions[j].initial_pressure_pa=pressure_[j];
    return FullFieldCoupler(std::move(models),std::move(junctions),time_);
}
void FullFieldCoupler::save_checkpoint(std::ostream& out)const{
    std::ostringstream s;s.imbue(std::locale::classic());
    s<<std::setprecision(std::numeric_limits<double>::max_digits10);
    s<<"EONFULLFIELD 1 "<<time_<<' '<<junctions_.size()<<' '<<models_.size()<<'\n';
    for(std::size_t j=0;j<junctions_.size();++j){
        const auto& x=junctions_[j];
        s<<std::quoted(x.name)<<' '<<pressure_[j]<<' '<<x.ports.size();
        for(const auto& p:x.ports)s<<' '<<p.model<<' '<<p.port;
        s<<'\n';
    }
    for(const auto& m:models_){
        m->validate_checkpoint_time(time_);
        s<<std::quoted(m->checkpoint())<<'\n';
    }
    const auto data=s.str();
    out.write(data.data(),static_cast<std::streamsize>(data.size()));
    if(!out)throw std::runtime_error("Full-field checkpoint write failed");
}
void FullFieldCoupler::load_checkpoint(std::istream& in){
    struct LocaleGuard{
        std::istream& stream;std::locale previous;
        ~LocaleGuard()noexcept{try{stream.imbue(previous);}catch(...){}}
    } guard{in,in.getloc()};
    in.imbue(std::locale::classic());
    std::string magic;int version=0;double t=0.;std::size_t nj=0,nm=0;
    if(!(in>>magic>>version>>t>>nj>>nm)||magic!="EONFULLFIELD"||version!=1||
       !std::isfinite(t)||t<0.||nj!=junctions_.size()||nm!=models_.size())
        throw std::invalid_argument("Incompatible full-field checkpoint");
    Vector pressure(nj);
    for(std::size_t j=0;j<nj;++j){
        std::string name;std::size_t np=0;const auto& x=junctions_[j];
        in>>std::ws;
        if(in.peek()!='"'||!(in>>std::quoted(name)>>pressure[j]>>np)||
           name!=x.name||!std::isfinite(pressure[j])||np!=x.ports.size())
            throw std::invalid_argument("Full-field checkpoint junction mismatch");
        for(const auto& expected:x.ports){
            Endpoint e{};
            if(!(in>>e.model>>e.port)||e.model!=expected.model||e.port!=expected.port)
                throw std::invalid_argument("Full-field checkpoint topology mismatch");
        }
    }
    auto candidate=clone();
    for(std::size_t k=0;k<nm;++k){
        std::string payload;in>>std::ws;
        if(in.peek()!='"'||!(in>>std::quoted(payload)))
            throw std::invalid_argument("Truncated full-field checkpoint");
        auto& m=candidate.models_[k];
        m->restore_checkpoint(payload);
        if(m->port_count()!=map_[k].size())
            throw std::invalid_argument("Full-field checkpoint changed port count");
        m->validate_checkpoint_time(t);
    }
    in>>std::ws;
    if(in.bad()||!in.eof())throw std::invalid_argument("Trailing or unreadable full-field checkpoint data");
    models_.swap(candidate.models_);pressure_.swap(pressure);time_=t;
}
}
