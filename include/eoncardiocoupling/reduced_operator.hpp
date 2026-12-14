#pragma once
#include <eoncardiocoupling/linearization.hpp>
#include <functional>
#include <mutex>

namespace eon::cardio::coupling::linearization {

// All callbacks must represent ONE frozen linearization, be deterministic,
// and leave accepted and candidate physical state unchanged. The backend
// owns its factor/preconditioner and any collective execution requirements.
// No transpose, MPI ownership, or full-field nonlinear acceptance is implied.
using LinearAction = std::function<Vector(const Vector&)>;
struct DomainActions {
    Vector residual, volume;
    LinearAction A, solve_A, B, C, D;
    // Native residual units; configure these to match backend row scaling.
    double solve_relative_tol=1e-10, solve_absolute_tol=0.;
};

inline Vector checked_action(const LinearAction& action,const Vector& x,
                             std::size_t output,const char* msg){
    if(!action)throw std::invalid_argument("Missing domain linear action");
    finite_vector(x,"Nonfinite domain action input");
    auto y=action(x);
    if(y.size()!=output)throw std::invalid_argument(msg);
    finite_vector(y,msg);
    return y;
}

inline double action_norm(const Vector& v){
    double n=0.;
    for(double x:v)n=std::hypot(n,x);
    if(!std::isfinite(n))throw TrialFailure("Nonfinite action norm");
    return n;
}

inline void validate(const DomainActions& a){
    if(a.volume.empty()||!a.A||!a.solve_A||!a.B||!a.C||!a.D||
       !std::isfinite(a.solve_relative_tol)||a.solve_relative_tol<0.||
       a.solve_relative_tol>=1.||
       !std::isfinite(a.solve_absolute_tol)||a.solve_absolute_tol<0.)
        throw std::invalid_argument("Invalid domain action contract");
    finite_vector(a.residual,"Nonfinite domain residual");
    finite_vector(a.volume,"Nonfinite domain volume");
}

inline Vector checked_internal_solve(const DomainActions& a,const Vector& rhs){
    const auto n=a.residual.size();
    if(rhs.size()!=n)throw std::invalid_argument("Internal action RHS shape");
    auto x=checked_action(a.solve_A,rhs,n,"Invalid internal correction");
    auto r=checked_action(a.A,x,n,"Invalid internal residual action");
    for(std::size_t i=0;i<n;++i)r[i]-=rhs[i];
    finite_vector(r,"Nonfinite internal true residual");
    const double limit=a.solve_absolute_tol+a.solve_relative_tol*action_norm(rhs);
    if(!std::isfinite(limit)||action_norm(r)>limit)
        throw TrialFailure("Internal action true residual above tolerance");
    return x;
}

// Small dense oracle adapter. Production backends may instead supply native
// A/solve_A and B/C/D actions without constructing a dense internal block.
namespace dense_action_detail {
enum class InversePolicy { none,eager,lazy_reference };
struct LazyDenseInverse {
    std::shared_ptr<const DomainBlock> block;
    std::once_flag once;
    std::unique_ptr<const DenseFactor> factor;
    explicit LazyDenseInverse(std::shared_ptr<const DomainBlock> b):block(std::move(b)){}
    Vector solve(const Vector& rhs){
        if(rhs.size()!=block->residual.size())
            throw std::invalid_argument("Dense reference PC RHS shape");
        finite_vector(rhs,"Nonfinite dense reference PC RHS");
        // Construct only on an explicit local inverse request. If A is
        // singular, failure is local to that request; exact actions survive.
        std::call_once(once,[this]{factor=std::make_unique<const DenseFactor>(block->A);});
        return factor->solve(rhs);
    }
};
inline DomainActions dense_actions_impl(DomainBlock block,InversePolicy policy){
    validate(block);
    const auto p=std::make_shared<const DomainBlock>(std::move(block));
    LinearAction inverse;
    if(policy==InversePolicy::eager){
        const auto f=std::make_shared<const DenseFactor>(p->A);
        inverse=[f](const Vector& x){return f->solve(x);};
    }else if(policy==InversePolicy::lazy_reference){
        const auto f=std::make_shared<LazyDenseInverse>(p);
        inverse=[f](const Vector& x){return f->solve(x);};
    }
    auto product=[p](const Matrix DomainBlock::* field,std::size_t cols){
        return LinearAction([p,field,cols](const Vector& x){
            if(x.size()!=cols)throw std::invalid_argument("Dense action input shape");
            const auto& mat=p.get()->*field;
            Vector y(mat.size());
            for(std::size_t i=0;i<mat.size();++i)
                for(std::size_t j=0;j<cols;++j)y[i]+=mat[i][j]*x[j];
            return y;
        });
    };
    const auto n=p->residual.size(),m=p->volume.size();
    return {p->residual,p->volume,product(&DomainBlock::A,n),
        std::move(inverse),
        product(&DomainBlock::B,m),product(&DomainBlock::C,n),
        product(&DomainBlock::D,m)};
}
} // namespace dense_action_detail
inline DomainActions make_dense_actions(DomainBlock block){
    return dense_action_detail::dense_actions_impl(std::move(block),dense_action_detail::InversePolicy::eager);
}
// Exact dense reference actions only. No factorization or solve_A: the
// complete full-field system may be invertible even if A is singular.
inline DomainActions make_dense_full_field_actions(DomainBlock block){
    return dense_action_detail::dense_actions_impl(std::move(block),dense_action_detail::InversePolicy::none);
}
// Bounded reference preconditioner only. Exact products retain the same
// immutable block; A is factored lazily on first solve_A, not on assembly
// or exact action. This is not a scalable native sparse preconditioner.
inline DomainActions make_dense_full_field_reference_pc_actions(DomainBlock block){
    if(block.residual.size()>2048)
        throw std::invalid_argument("Dense full-field reference PC bound exceeded");
    return dense_action_detail::dense_actions_impl(std::move(block),
        dense_action_detail::InversePolicy::lazy_reference);
}

struct BlockResidual {
    std::vector<Vector> internal;
    Vector junction;
};

// Matrix-free action of S = sum E_k^T (D_k-C_k A_k^-1 B_k) E_k.
// E gathers a global pressure to local ports (possibly repeated junctions).
// E^T scatters by addition. Memory does not include a global JxJ matrix or
// an internal-state-by-all-ports response matrix.
class ReducedOperator {
    std::vector<DomainActions> domains_;
    std::vector<std::vector<std::size_t>> map_;
    std::size_t n_;
    std::vector<Vector> offset_;
    Vector rhs_;

    void pressure_shape(const Vector& p)const{
        if(p.size()!=n_)throw std::invalid_argument("Reduced pressure shape");
        finite_vector(p,"Nonfinite reduced pressure");
    }
    Vector gather(std::size_t k,const Vector& p)const{
        Vector local;local.reserve(map_[k].size());
        for(auto j:map_[k])local.push_back(p[j]);
        return local;
    }
    void scatter(std::size_t k,const Vector& local,Vector& global,double scale=1.)const{
        for(std::size_t i=0;i<local.size();++i)global[map_[k][i]]+=scale*local[i];
    }
    Vector response(const DomainActions& a,const Vector& local)const{
        auto b=checked_action(a.B,local,a.residual.size(),"Invalid F_p action");
        for(double& v:b)v=-v;
        return checked_internal_solve(a,b);
    }
public:
    ReducedOperator(std::vector<DomainActions> domains,
        std::vector<std::vector<std::size_t>> map,std::size_t junctions):
        domains_(std::move(domains)),map_(std::move(map)),n_(junctions),rhs_(junctions){
        if(!n_||domains_.empty()||domains_.size()!=map_.size())
            throw std::invalid_argument("Invalid reduced operator topology");
        std::vector<std::size_t> degree(n_);
        // Validate complete topology BEFORE invoking any backend callbacks.
        for(std::size_t k=0;k<domains_.size();++k){
            validate(domains_[k]);
            if(map_[k].size()!=domains_[k].volume.size())
                throw std::invalid_argument("Reduced domain port map shape");
            for(auto j:map_[k]){
                if(j>=n_)throw std::invalid_argument("Reduced junction out of range");
                ++degree[j];
            }
        }
        for(auto d:degree)if(d<2)throw std::invalid_argument("Reduced junction needs at least two ports");
        offset_.reserve(domains_.size());
        for(std::size_t k=0;k<domains_.size();++k){
            const auto& a=domains_[k];
            auto f=a.residual;for(double& v:f)v=-v;
            offset_.push_back(checked_internal_solve(a,f));
            auto c=checked_action(a.C,offset_.back(),a.volume.size(),"Invalid V_x action");
            for(std::size_t i=0;i<c.size();++i)c[i]+=a.volume[i];
            scatter(k,c,rhs_,-1.);
        }
        finite_vector(rhs_,"Nonfinite reduced RHS");
    }
    std::size_t size()const noexcept{return n_;}
    // rhs = -sum E^T (V-C A^-1 F)
    const Vector& rhs()const noexcept{return rhs_;}
    Vector apply(const Vector& p)const{
        pressure_shape(p);
        Vector y(n_);
        for(std::size_t k=0;k<domains_.size();++k){
            const auto& a=domains_[k];const auto local=gather(k,p);
            auto dx=response(a,local);
            auto c=checked_action(a.C,dx,a.volume.size(),"Invalid V_x action");
            auto d=checked_action(a.D,local,a.volume.size(),"Invalid V_p action");
            for(std::size_t i=0;i<c.size();++i)c[i]+=d[i];
            scatter(k,c,y);
        }
        finite_vector(y,"Nonfinite reduced product");
        return y;
    }
    NewtonCorrection recover(const Vector& p)const{
        pressure_shape(p);
        NewtonCorrection out;out.pressure_pa=p;
        for(std::size_t k=0;k<domains_.size();++k){
            auto dx=response(domains_[k],gather(k,p));
            for(std::size_t i=0;i<dx.size();++i)dx[i]+=offset_[k][i];
            finite_vector(dx,"Nonfinite recovered state");
            out.state.push_back(std::move(dx));
        }
        return out;
    }
    // Recompute full linear residual, not the preconditioned Krylov norm.
    // Internal row units remain backend-specific; global junctions use m^3.
    BlockResidual residual(const NewtonCorrection& correction)const{
        pressure_shape(correction.pressure_pa);
        if(correction.state.size()!=domains_.size())
            throw std::invalid_argument("Recovered domain count mismatch");
        BlockResidual out;out.junction.assign(n_,0.);
        // Sum physical base exchanges separately from their linearized
        // changes. Adding a tiny correction to a large opposing port
        // volume before scattering can destroy all its significant bits.
        // Evaluate C on the *recovered* state; do not substitute the
        // condensed operator residual for this full-equation audit.
        Vector base(n_,0.),increment(n_,0.);
        for(std::size_t k=0;k<domains_.size();++k){
            const auto& a=domains_[k];const auto& dx=correction.state[k];
            if(dx.size()!=a.residual.size())throw std::invalid_argument("Recovered state shape");
            auto p=gather(k,correction.pressure_pa);
            auto r=checked_action(a.A,dx,a.residual.size(),"Invalid F_x action");
            auto b=checked_action(a.B,p,a.residual.size(),"Invalid F_p action");
            for(std::size_t i=0;i<r.size();++i)r[i]+=b[i]+a.residual[i];
            finite_vector(r,"Nonfinite full internal residual");
            out.internal.push_back(std::move(r));
            auto c=checked_action(a.C,dx,a.volume.size(),"Invalid V_x action");
            auto d=checked_action(a.D,p,a.volume.size(),"Invalid V_p action");
            for(std::size_t i=0;i<c.size();++i)c[i]+=d[i];
            scatter(k,a.volume,base);scatter(k,c,increment);
        }
        for(std::size_t i=0;i<n_;++i)out.junction[i]=base[i]+increment[i];
        finite_vector(out.junction,"Nonfinite full junction residual");
        return out;
    }
};

} // namespace eon::cardio::coupling::linearization
