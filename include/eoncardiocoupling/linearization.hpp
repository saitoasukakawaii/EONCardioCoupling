#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace eon::cardio::coupling::linearization {
// Linearized at one specified trial, accepted history frozen.
// F is internal residual (native row units); V is signed inward integrated
// volume in m^3. Port pressures ALWAYS use Pa; state units are domain-specific.
// A=F_x, B=F_p, C=V_x, D=V_p.
struct DomainBlock {
    Vector residual, volume;
    Matrix A,B,C,D;
};
inline void finite_vector(const Vector& v,const char* msg){
    for(double x:v)if(!std::isfinite(x))throw TrialFailure(msg);
}
inline void shape(const Matrix& M,std::size_t rows,std::size_t cols,const char* msg){
    if(M.size()!=rows)throw std::invalid_argument(msg);
    for(const auto& v:M){if(v.size()!=cols)throw std::invalid_argument(msg);finite_vector(v,msg);}
}
inline void validate(const DomainBlock& b){
    const auto n=b.residual.size(),m=b.volume.size();
    if(!m)throw std::invalid_argument("Linearized domain has no ports");
    finite_vector(b.residual,"Nonfinite domain residual");finite_vector(b.volume,"Nonfinite port volume");
    shape(b.A,n,n,"F_x shape or entries");shape(b.B,n,m,"F_p shape or entries");
    shape(b.C,m,n,"V_x shape or entries");shape(b.D,m,m,"V_p shape or entries");
}
// Reference factor for small native 0D domains and reduced interfaces;
// not a scalable full-field FSI factor. Factor once for multiple RHS.
class DenseFactor {
    Matrix lu_;
    std::vector<std::size_t> piv_;
public:
    explicit DenseFactor(Matrix a):lu_(std::move(a)),piv_(lu_.size()){
        const auto n=lu_.size();shape(lu_,n,n,"Dense factor shape or entries");
        Vector scale(n);
        for(std::size_t i=0;i<n;++i){
            for(double v:lu_[i])scale[i]=std::max(scale[i],std::abs(v));
            if(!(scale[i]>0))throw TrialFailure("Zero domain tangent row");
        }
        for(std::size_t k=0;k<n;++k){
            auto p=k;
            for(std::size_t i=k+1;i<n;++i)
                if(std::abs(lu_[i][k])/scale[i]>std::abs(lu_[p][k])/scale[p])p=i;
            if(!(std::abs(lu_[p][k])>32*std::numeric_limits<double>::epsilon()*scale[p]))
                throw TrialFailure("Singular domain tangent; inspect pressure reference");
            piv_[k]=p;std::swap(lu_[k],lu_[p]);std::swap(scale[k],scale[p]);
            for(std::size_t i=k+1;i<n;++i){
                lu_[i][k]/=lu_[k][k];
                for(std::size_t j=k+1;j<n;++j)lu_[i][j]-=lu_[i][k]*lu_[k][j];
            }
        }
        shape(lu_,n,n,"Nonfinite domain factor");
    }
    Vector solve(Vector b)const{
        const auto n=lu_.size();if(b.size()!=n)throw std::invalid_argument("Domain solve RHS shape");
        finite_vector(b,"Nonfinite domain solve RHS");
        for(std::size_t k=0;k<n;++k)std::swap(b[k],b[piv_[k]]);
        for(std::size_t i=0;i<n;++i)for(std::size_t j=0;j<i;++j)b[i]-=lu_[i][j]*b[j];
        for(std::size_t i=n;i-->0;){
            for(std::size_t j=i+1;j<n;++j)b[i]-=lu_[i][j]*b[j];
            b[i]/=lu_[i][i];
        }
        finite_vector(b,"Nonfinite domain correction");return b;
    }
};
struct CondensedBlock {
    // dx = state_offset + state_response*dp;
    // interface residual after linearized elimination: g + J*dp.
    Vector state_offset,g;
    Matrix state_response,J;
    Vector recover(const Vector& dp)const{
        if(dp.size()!=g.size())throw std::invalid_argument("Recovery pressure shape");
        finite_vector(dp,"Nonfinite pressure correction");
        Vector dx=state_offset;
        for(std::size_t i=0;i<dx.size();++i)
            for(std::size_t j=0;j<dp.size();++j)dx[i]+=state_response[i][j]*dp[j];
        finite_vector(dx,"Nonfinite recovered state correction");return dx;
    }
};
inline CondensedBlock condense(const DomainBlock& b){
    validate(b);const auto n=b.residual.size(),m=b.volume.size();
    DenseFactor f(b.A);
    CondensedBlock out;out.state_offset=b.residual;
    for(double& v:out.state_offset)v=-v;
    out.state_offset=f.solve(std::move(out.state_offset));
    out.state_response.assign(n,Vector(m));
    for(std::size_t k=0;k<m;++k){
        Vector rhs(n);for(std::size_t i=0;i<n;++i)rhs[i]=-b.B[i][k];
        const auto col=f.solve(std::move(rhs));
        for(std::size_t i=0;i<n;++i)out.state_response[i][k]=col[i];
    }
    out.g=b.volume;out.J=b.D;
    for(std::size_t i=0;i<m;++i)for(std::size_t k=0;k<n;++k){
        out.g[i]+=b.C[i][k]*out.state_offset[k];
        for(std::size_t j=0;j<m;++j)out.J[i][j]+=b.C[i][k]*out.state_response[k][j];
    }
    finite_vector(out.g,"Nonfinite condensed residual");shape(out.J,m,m,"Nonfinite condensed tangent");
    return out;
}
struct NewtonCorrection {
    Vector pressure_pa;
    std::vector<Vector> state;
};
// Global block elimination of ONE Newton linearization, including nonzero
// internal residual. Repeated ports at a junction sum by chain rule. No
// physical state mutation, nonlinear acceptance or full-field solve implied.
inline NewtonCorrection solve_condensed(const std::vector<DomainBlock>& domains,
    const std::vector<std::vector<std::size_t>>& port_map,std::size_t junctions,
    std::size_t max_dense_junctions=1024){
    if(!junctions||!max_dense_junctions||max_dense_junctions>4096||junctions>max_dense_junctions||
       domains.empty()||domains.size()!=port_map.size())
        throw std::invalid_argument("Invalid dense block reference topology or limit");
    std::vector<std::size_t> degree(junctions);
    for(std::size_t k=0;k<domains.size();++k){
        if(port_map[k].size()!=domains[k].volume.size())throw std::invalid_argument("Domain port map shape");
        for(auto j:port_map[k]){if(j>=junctions)throw std::invalid_argument("Domain junction out of range");++degree[j];}
    }
    for(auto d:degree)if(d<2)throw std::invalid_argument("Linearized junction needs at least two ports");
    std::vector<CondensedBlock> blocks;blocks.reserve(domains.size());
    Matrix J(junctions,Vector(junctions));Vector rhs(junctions);
    for(std::size_t k=0;k<domains.size();++k){
        blocks.push_back(condense(domains[k]));const auto& c=blocks.back();const auto& map=port_map[k];
        for(std::size_t i=0;i<map.size();++i){
            rhs[map[i]]-=c.g[i];
            for(std::size_t j=0;j<map.size();++j)J[map[i]][map[j]]+=c.J[i][j];
        }
    }
    NewtonCorrection result;result.pressure_pa=DenseFactor(std::move(J)).solve(std::move(rhs));
    for(std::size_t k=0;k<domains.size();++k){
        Vector local;for(auto j:port_map[k])local.push_back(result.pressure_pa[j]);
        result.state.push_back(blocks[k].recover(local));
    }
    return result;
}
} // namespace eon::cardio::coupling::linearization
