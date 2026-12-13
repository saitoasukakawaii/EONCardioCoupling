#include <eoncardiocoupling/team_coupler.hpp>
#include "petsc_solver.hpp"
#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>

namespace eon::cardio::coupling {
namespace {
using detail::petsc_check;
using detail::petsc_index;
namespace lin=linearization;
void mpi(int code){if(code!=MPI_SUCCESS)throw std::runtime_error("Domain team MPI error");}
bool positive(double v){return std::isfinite(v)&&v>0.;}
// Each phase must itself be local or honor the collective contract of
// its communicator. Errors are voted before the next collective phase.
template<class F>void phase(MPI_Comm comm,F&& f){
    std::exception_ptr error;int code=0,all=0;
    try{f();}
    catch(const TrialFailure&){error=std::current_exception();code=1;}
    catch(const std::invalid_argument&){error=std::current_exception();code=2;}
    catch(...){error=std::current_exception();code=3;}
    mpi(MPI_Allreduce(&code,&all,1,MPI_INT,MPI_MAX,comm));
    if(!all)return;
    if(code==all&&error)std::rethrow_exception(error);
    if(all==1)throw TrialFailure("Another domain team rejected the trial");
    if(all==2)throw std::invalid_argument("Another domain team rejected configuration");
    throw std::runtime_error("Another domain team failed");
}
void agree(MPI_Comm comm,const Vector& v){
    phase(comm,[&]{if(v.size()>static_cast<std::size_t>(std::numeric_limits<int>::max()))
        throw std::invalid_argument("Domain team agreement count");lin::finite_vector(v,"Nonfinite team agreement");});
    const int n=static_cast<int>(v.size());int lo=0,hi=0;
    mpi(MPI_Allreduce(&n,&lo,1,MPI_INT,MPI_MIN,comm));
    mpi(MPI_Allreduce(&n,&hi,1,MPI_INT,MPI_MAX,comm));
    if(lo!=hi)throw std::invalid_argument("Domain team vector sizes differ");
    Vector root=v;mpi(MPI_Bcast(root.data(),n,MPI_DOUBLE,0,comm));
    phase(comm,[&]{if(root!=v)throw std::invalid_argument("Domain team values disagree");});
}
void assemble(Vec v){
    petsc_check(VecAssemblyBegin(v),"VecAssemblyBegin");
    petsc_check(VecAssemblyEnd(v),"VecAssemblyEnd");
}
Vector read(Vec v){
    PetscInt n=0;petsc_check(VecGetLocalSize(v,&n),"VecGetLocalSize");
    Vector x(static_cast<std::size_t>(n));const PetscScalar* p=nullptr;
    petsc_check(VecGetArrayRead(v,&p),"VecGetArrayRead");
    if(n)std::copy_n(p,x.size(),x.begin());
    petsc_check(VecRestoreArrayRead(v,&p),"VecRestoreArrayRead");
    return x;
}
void add(Vec v,const std::vector<std::size_t>& map,const Vector& value,InsertMode mode=ADD_VALUES){
    if(map.size()!=value.size())throw std::logic_error("Team port insertion shape");
    for(std::size_t i=0;i<map.size();++i)
        petsc_check(VecSetValue(v,petsc_index(map[i]),value[i],mode),"VecSetValue");
}
}
DomainTeam::DomainTeam(MPI_Comm world,int color):world_(world),color_(color){
    detail::require_petsc();
    if(world==MPI_COMM_NULL)throw std::invalid_argument("Null domain-team world");
    phase(world,[&]{if(color<0)throw std::invalid_argument("Invalid domain-team color");});
    int rank=0;mpi(MPI_Comm_rank(world,&rank));
    mpi(MPI_Comm_split(world,color,rank,&native_));
    try{
        mpi(MPI_Comm_rank(native_,&rank_));
        mpi(MPI_Comm_split(world,rank_==0?0:MPI_UNDEFINED,rank,&leaders_));
    }catch(...){MPI_Comm_free(&native_);throw;}
}
DomainTeam::~DomainTeam(){
    if(leaders_!=MPI_COMM_NULL)MPI_Comm_free(&leaders_);
    if(native_!=MPI_COMM_NULL)MPI_Comm_free(&native_);
}

struct TeamCoupler::Impl {
    const DomainTeam& team;
    std::unique_ptr<Model> model;
    std::size_t n;
    std::vector<std::size_t> map;
    Vector pressure;
    double time;
    // Only leaders allocate distributed vectors; no full interface vector.
    Vec residual=nullptr,magnitude=nullptr,slots=nullptr;
    IS from=nullptr,to=nullptr;VecScatter scatter=nullptr;
    Impl(const DomainTeam& t,std::unique_ptr<Model> m,std::size_t count,
         std::vector<std::size_t> ports,Vector p,double s):
        team(t),model(std::move(m)),n(count),map(std::move(ports)),pressure(std::move(p)),time(s){}
    ~Impl(){
        if(scatter)VecScatterDestroy(&scatter);
        if(from)ISDestroy(&from);if(to)ISDestroy(&to);
        if(slots)VecDestroy(&slots);if(magnitude)VecDestroy(&magnitude);
        if(residual)VecDestroy(&residual);
    }
    template<class F>void on_leaders(F&& f){
        phase(team.world(),[&]{if(team.leader())f();});
    }
    void initialize(){
        phase(team.world(),[&]{
            if(!n||!model||map.empty()||map.size()!=pressure.size()||model->port_count()!=map.size()||
               !std::isfinite(time)||time<0.||n>9007199254740991ULL)
                throw std::invalid_argument("Invalid team coupler topology");
            petsc_index(n);petsc_index(map.size());lin::finite_vector(pressure,"Nonfinite team pressure");
            for(auto j:map)if(j>=n)throw std::invalid_argument("Team junction out of range");
        });
        agree(team.world(),{double(n),time});
        phase(team.world(),[&]{
            Vector ids;for(auto j:map)ids.push_back(double(j));
            agree(team.native(),ids);agree(team.native(),pressure);
        });
        on_leaders([&]{
            const auto comm=team.leaders();
            petsc_check(VecCreateMPI(comm,PETSC_DECIDE,petsc_index(n),&residual),"VecCreateMPI");
            petsc_check(VecDuplicate(residual,&magnitude),"VecDuplicate");
            petsc_check(VecCreateSeq(PETSC_COMM_SELF,petsc_index(map.size()),&slots),"VecCreateSeq");
            std::vector<PetscInt> indices;for(auto j:map)indices.push_back(petsc_index(j));
            const auto count=petsc_index(indices.size());
            petsc_check(ISCreateGeneral(PETSC_COMM_SELF,count,indices.data(),PETSC_COPY_VALUES,&from),"ISCreateGeneral");
            petsc_check(ISCreateStride(PETSC_COMM_SELF,count,0,1,&to),"ISCreateStride");
            petsc_check(VecScatterCreate(residual,from,slots,to,&scatter),"VecScatterCreate");
            petsc_check(VecSet(magnitude,0.),"VecSet degree");
            phase(comm,[&]{add(magnitude,map,Vector(map.size(),1.));});
            assemble(magnitude);
            phase(comm,[&]{for(double d:read(magnitude))if(d<2.||!std::isfinite(d))
                throw std::invalid_argument("Every distributed team junction needs two ports");});
            // Identical INSERT_VALUES are legal. Verify the chosen global
            // value at every port afterward, rejecting any disagreement.
            petsc_check(VecSet(residual,0.),"VecSet pressure");
            phase(comm,[&]{add(residual,map,pressure,INSERT_VALUES);});
            assemble(residual);
            petsc_check(VecScatterBegin(scatter,residual,slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterBegin");
            petsc_check(VecScatterEnd(scatter,residual,slots,INSERT_VALUES,SCATTER_FORWARD),"VecScatterEnd");
            phase(comm,[&]{if(read(slots)!=pressure)
                throw std::invalid_argument("Initial pressure differs at a shared team junction");});
        });
    }
    struct Balance{bool accepted=false;double max_flow=0.;};
    Balance balance(const Vector& v,double h,const TeamNewtonOptions& o){
        double value=0.;int accepted=0;
        on_leaders([&]{
            const auto comm=team.leaders();
            petsc_check(VecSet(residual,0.),"VecSet residual");
            petsc_check(VecSet(magnitude,0.),"VecSet magnitude");
            phase(comm,[&]{
                Vector q=v,a=v;
                for(std::size_t i=0;i<q.size();++i){q[i]/=h;a[i]=std::abs(q[i]);}
                lin::finite_vector(q,"Invalid team flow");add(residual,map,q);add(magnitude,map,a);
            });
            assemble(residual);assemble(magnitude);
            double local=0.;int pass=1;
            phase(comm,[&]{
                const auto r=read(residual),m=read(magnitude);
                for(std::size_t i=0;i<r.size();++i){
                    const double tol=o.abs_flow_tol+o.rel_flow_tol*m[i];
                    if(!std::isfinite(r[i])||!std::isfinite(tol))throw TrialFailure("Invalid global team residual");
                    local=std::max(local,std::abs(r[i]));if(std::abs(r[i])>tol)pass=0;
                }
            });
            mpi(MPI_Allreduce(&local,&value,1,MPI_DOUBLE,MPI_MAX,comm));
            mpi(MPI_Allreduce(&pass,&accepted,1,MPI_INT,MPI_MIN,comm));
        });
        // World rank zero is necessarily a team leader (split key is rank).
        mpi(MPI_Bcast(&value,1,MPI_DOUBLE,0,team.world()));
        mpi(MPI_Bcast(&accepted,1,MPI_INT,0,team.world()));
        return {accepted!=0,value};
    }
    struct Trial {std::unique_ptr<Model> candidate;Vector v;};
    PressureWaveform boundary(const Vector& p,const TeamNewtonOptions& o)const{
        return {o.waveform==Waveform::held?p:pressure,p,o.waveform};
    }
    // Team-local phases allow different numbers of FD columns in different
    // teams. The caller votes on world only after every team completes.
    Trial evaluate(const PressureWaveform& w,double h,std::size_t& count){
        Trial z;const auto comm=team.native();
        phase(comm,[&]{z.candidate=model->clone();if(!z.candidate||z.candidate->port_count()!=map.size())
            throw std::logic_error("Team model clone shape");});
        phase(comm,[&]{++count;z.v=z.candidate->advance_waveform(time,h,w);
            if(z.v.size()!=map.size())throw std::logic_error("Team trial volume shape");
            lin::finite_vector(z.v,"Nonfinite team trial volume");});
        agree(comm,z.v);return z;
    }
    Matrix jacobian(const Trial& e,const PressureWaveform& w,double h,const TeamNewtonOptions& o,std::size_t& count){
        Matrix jac;const auto comm=team.native();const auto m=map.size();
        phase(comm,[&]{
            if(o.analytic_jacobian){jac=model->volume_jacobian(time,h,w);
                if(jac.empty())jac=e.candidate->trial_volume_jacobian();}
        });
        // Agree on availability before selecting different control flow.
        agree(comm,{double(jac.size())});
        if(jac.empty()){
            jac.assign(m,Vector(m));
            for(std::size_t k=0;k<m;++k){
                const double dp=o.fd_relative_step*std::max(o.pressure_scale_pa,std::abs(w.end_pa[k]));
                bool ok=false;
                for(double sign:{1.,-1.}){
                    auto z=w;z.end_pa[k]+=sign*dp;
                    if(z.kind==Waveform::held)z.start_pa[k]=z.end_pa[k];
                    const double delta=z.end_pa[k]-w.end_pa[k];
                    if(!std::isfinite(delta)||delta==0.||!std::isfinite(z.end_pa[k]))continue;
                    try{
                        auto q=evaluate(z,h,count);
                        for(std::size_t l=0;l<m;++l)jac[l][k]=(q.v[l]-e.v[l])/delta;
                        ok=true;break;
                    }catch(const TrialFailure&){}
                }
                if(!ok)throw TrialFailure("Both native team FD directions failed");
            }
        }
        phase(comm,[&]{if(jac.size()!=m)throw std::logic_error("Team Jacobian shape");
            for(const auto& row:jac){if(row.size()!=m)throw std::logic_error("Team Jacobian row");
                lin::finite_vector(row,"Nonfinite team Jacobian");}});
        for(const auto& row:jac)agree(comm,row);
        return jac;
    }
    TeamStepReport step(double h,const TeamNewtonOptions& o){
        phase(team.world(),[&]{
            if(!positive(h)||!std::isfinite(time+h)||time+h<=time||
                !positive(o.abs_flow_tol)||!std::isfinite(o.rel_flow_tol)||o.rel_flow_tol<0.||
                !positive(o.pressure_scale_pa)||!positive(o.flow_scale_m3_s)||
                !positive(o.fd_relative_step)||o.fd_relative_step>=.1||
                !positive(o.linear_relative_tol)||o.linear_relative_tol>=1.||
                !o.max_iterations||!o.max_backtracks||!o.restart||!o.max_linear_iterations||
                (o.waveform!=Waveform::held&&o.waveform!=Waveform::linear))
                throw std::invalid_argument("Invalid team Newton controls");
            petsc_index(o.restart);petsc_index(o.max_linear_iterations);
            if(o.max_iterations>9007199254740991ULL||o.max_backtracks>9007199254740991ULL)
                throw std::invalid_argument("Team Newton iteration limit overflow");
        });
        agree(team.world(),{h,time,o.abs_flow_tol,o.rel_flow_tol,o.pressure_scale_pa,o.flow_scale_m3_s,
            o.fd_relative_step,o.linear_relative_tol,double(o.max_iterations),double(o.max_backtracks),
            double(o.restart),double(o.max_linear_iterations),double(o.analytic_jacobian),double(o.waveform)});
        const double end=time+h;h=end-time;
        Vector p=pressure;Trial e;std::size_t trials=0,iterations=0,matvecs=0;
        phase(team.world(),[&]{e=evaluate(boundary(p,o),h,trials);});
        auto current=balance(e.v,h,o);
        for(std::size_t iter=0;;++iter){
            if(current.accepted){
                TeamStepReport report{time,end,current.max_flow,p,e.v,iter,trials,iterations,matvecs};
                model.swap(e.candidate);pressure.swap(p);time=end;return report;
            }
            if(iter>=o.max_iterations)throw TrialFailure("Team Newton iteration limit reached");
            Matrix J;
            phase(team.world(),[&]{J=jacobian(e,boundary(p,o),h,o,trials);});
            Vector dp(map.size());std::size_t its=0,calls=0;
            on_leaders([&]{
                const auto m=map.size();
                std::vector<lin::DomainActions> actions;
                std::vector<std::vector<std::size_t>> maps;
                lin::DistributedReducedOptions opts;
                phase(team.leaders(),[&]{
                    lin::DomainBlock b;
                    b.volume=e.v;b.C.assign(m,Vector{});b.D=J;
                    opts.jacobi=true;opts.relative_tol=o.linear_relative_tol;
                    opts.absolute_tol_m3=.01*h*o.abs_flow_tol;opts.restart=o.restart;
                    if(!std::isfinite(opts.absolute_tol_m3))throw TrialFailure("Nonfinite team absolute tolerance");opts.max_iterations=o.max_linear_iterations;
                    for(std::size_t k=0;k<m;++k)for(std::size_t l=0;l<m;++l)
                        if(map[k]==map[l])opts.diagonal_contributions.push_back({map[k],J[k][l]});
                    actions.push_back(lin::make_dense_actions(std::move(b)));maps.push_back(map);
                });
                const auto result=lin::solve_distributed_reduced_petsc(team.leaders(),n,actions,maps,opts);
                dp=result.local_port_pressure_pa.at(0);its=result.iterations;calls=result.matvecs;
            });
            mpi(MPI_Bcast(dp.data(),static_cast<int>(dp.size()),MPI_DOUBLE,0,team.native()));
            unsigned long long counts[2]{static_cast<unsigned long long>(its),static_cast<unsigned long long>(calls)};
            mpi(MPI_Bcast(counts,2,MPI_UNSIGNED_LONG_LONG,0,team.world()));
            iterations+=counts[0];matvecs+=counts[1];
            bool accepted=false;double alpha=1.;
            for(std::size_t k=0;k<o.max_backtracks;++k,alpha*=.5){
                Vector next=p;for(std::size_t i=0;i<p.size();++i)next[i]+=alpha*dp[i];
                Trial z;
                try{
                    phase(team.world(),[&]{lin::finite_vector(next,"Nonfinite team Newton pressure");});
                    phase(team.world(),[&]{z=evaluate(boundary(next,o),h,trials);});
                    const auto b=balance(z.v,h,o);
                    if(b.accepted||b.max_flow<current.max_flow*(1.-1e-4*alpha)){
                        p.swap(next);e=std::move(z);current=b;accepted=true;break;
                    }
                }catch(const TrialFailure&){}
            }
            if(!accepted)throw TrialFailure("Team Newton line search failed");
        }
    }
};
TeamCoupler::TeamCoupler(const DomainTeam& t,std::unique_ptr<Model> m,std::size_t n,
    std::vector<std::size_t> map,Vector p,double time)
    :impl_(std::make_unique<Impl>(t,std::move(m),n,std::move(map),std::move(p),time)){impl_->initialize();}
TeamCoupler::~TeamCoupler()=default;
const Model& TeamCoupler::model()const noexcept{return *impl_->model;}
const Vector& TeamCoupler::local_pressure_pa()const noexcept{return impl_->pressure;}
double TeamCoupler::time_s()const noexcept{return impl_->time;}
TeamStepReport TeamCoupler::step(double h,const TeamNewtonOptions& o){return impl_->step(h,o);}
}
