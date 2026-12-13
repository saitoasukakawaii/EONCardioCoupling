#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include "interface_schur.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
namespace eon::cardio::coupling::detail {
inline double dot(const Vector& a,const Vector& b){return std::inner_product(a.begin(),a.end(),b.begin(),0.0);}
inline double norm2(const Vector& a){double v=0;for(double x:a)v=std::hypot(v,x);return v;}
inline Vector gmres(const Sparse& A,const Vector& b,const Options& o,std::size_t& iterations){
    const auto n=b.size();Vector x(n),diag(n,1);
    std::unique_ptr<InterfaceSchur> schur;
    if(o.sparse_preconditioner==SparsePreconditioner::interface_schur)schur=std::make_unique<InterfaceSchur>(A,o);
    if(!schur)for(std::size_t i=0;i<n;++i){
        double s=0;for(auto [j,v]:A[i]){if(!std::isfinite(v))throw TrialFailure("Nonfinite sparse Jacobian");s=std::max(s,std::abs(v));}
        if(s==0)throw TrialFailure("Zero sparse Jacobian row");
        auto d=A[i].find(i);diag[i]=(d!=A[i].end()&&std::abs(d->second)>s*1e-14)?d->second:s;
    }
    auto apply=[&](Vector v){
        if(schur)return schur->apply(v);
        for(std::size_t i=0;i<n;++i)v[i]/=diag[i];
        return v;
    };
    auto mul=[&](const Vector& v){Vector w(n);for(std::size_t i=0;i<n;++i)for(auto [j,a]:A[i])w[i]+=a*v[j];return apply(std::move(w));};
    Vector rhs=apply(b);
    const double tol=o.gmres_relative_tol*norm2(rhs);
    if(!std::isfinite(tol))throw TrialFailure("Nonfinite GMRES tolerance");
    const auto restart=std::min(n,o.gmres_restart);
    std::size_t used=0;
    for(;;){
        auto r=mul(x);for(std::size_t i=0;i<n;++i)r[i]=rhs[i]-r[i];
        const double beta=norm2(r);if(!std::isfinite(beta))throw TrialFailure("Nonfinite GMRES residual");
        if(beta<=tol){ // verify the unpreconditioned residual as well
            Vector raw(n);for(std::size_t i=0;i<n;++i){raw[i]=-b[i];for(auto [j,v]:A[i])raw[i]+=v*x[j];}
            if(norm2(raw)<=std::max(o.gmres_relative_tol*norm2(b)*10,1e-15))return x;
            throw TrialFailure("GMRES true residual above tolerance");
        }
        if(used>=o.gmres_max_iterations)throw TrialFailure("Interface GMRES iteration limit");
        const auto m=std::min(restart,o.gmres_max_iterations-used);
        Matrix V(m+1,Vector(n)),H(m+1,Vector(m));Vector g(m+1),cs(m),sn(m);g[0]=beta;
        for(std::size_t i=0;i<n;++i)V[0][i]=r[i]/beta;
        std::size_t k=0;
        for(;k<m;){
            auto w=mul(V[k]);
            // Two-pass modified Gram-Schmidt, for near-dependent directions.
            for(int pass=0;pass<2;++pass)for(std::size_t j=0;j<=k;++j){double a=dot(w,V[j]);H[j][k]+=a;for(std::size_t i=0;i<n;++i)w[i]-=a*V[j][i];}
            H[k+1][k]=norm2(w);const double hn=H[k+1][k];
            if(hn>0)for(std::size_t i=0;i<n;++i)V[k+1][i]=w[i]/hn;
            for(std::size_t j=0;j<k;++j){double a=H[j][k],d=H[j+1][k];H[j][k]=cs[j]*a+sn[j]*d;H[j+1][k]=-sn[j]*a+cs[j]*d;}
            const double den=std::hypot(H[k][k],H[k+1][k]);if(!std::isfinite(den)||den==0)throw TrialFailure("GMRES singular direction");
            cs[k]=H[k][k]/den;sn[k]=H[k+1][k]/den;H[k][k]=den;H[k+1][k]=0;
            g[k+1]=-sn[k]*g[k];g[k]*=cs[k];++k;++used;++iterations;
            if(std::abs(g[k])<=tol||hn==0)break;
        }
        Vector y(k);for(std::size_t j=k;j-->0;){double v=g[j];for(std::size_t l=j+1;l<k;++l)v-=H[j][l]*y[l];y[j]=v/H[j][j];}
        for(std::size_t j=0;j<k;++j)for(std::size_t i=0;i<n;++i)x[i]+=V[j][i]*y[j];
    }
}
}
