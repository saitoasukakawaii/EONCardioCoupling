#include "../src/sparse.hpp"
#include <eoncardiocoupling/reference_models.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace eon::cardio::coupling;
using namespace eon::cardio::coupling::detail;
void check(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
void near(double a,double b,double tol,const char* msg){check(std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=tol*(1+std::abs(b)),msg);}
Vector mul(const Sparse& A,const Vector& x){Vector y(x.size());for(std::size_t i=0;i<A.size();++i)for(auto [j,a]:A[i])y[i]+=a*x[j];return y;}
Sparse from_dense(const Matrix& a){Sparse A(a.size());for(std::size_t i=0;i<a.size();++i)for(std::size_t j=0;j<a[i].size();++j)if(a[i][j]!=0.)A[i][j]=a[i][j];return A;}
void factors(){
    const Sparse A=from_dense({{6,-2,1,.5,2},{1,7,-2,1,0},{3,1,8,-1,-2},{-.4,0,2,5,1},{-1,2,0,1,9}});
    const auto original=A;
    const Vector x{.2,-.5,1.7,2.,-3.};
    Options o;o.schur_retained_junctions={4,1};o.schur_interior_block_size=2;
    InterfaceSchur pc(A,o);check(pc.block_count()==2&&pc.dropped_entries()==4,"graph partition and dropped entries");
    auto P=A; // independent oracle: retained={4,1}; eliminated blocks {0,2},{3}
    for(auto i:{0u,2u}){P[i].erase(3);P[3].erase(i);}
    const auto a=pc.apply(mul(P,x));
    for(std::size_t i=0;i<x.size();++i)near(a[i],x[i],3e-14,"block Schur approximate matrix inverse");
    check(A==original,"PC modified full Jacobian");
    o.sparse_preconditioner=SparsePreconditioner::interface_schur;
    o.gmres_relative_tol=1e-12;std::size_t it=0;
    auto z=gmres(A,mul(A,x),o,it);
    for(std::size_t i=0;i<x.size();++i)near(z[i],x[i],1e-10,"GMRES with approximate Schur solves original matrix");
    check(it>1,"approximate PC should not be exact on this matrix");
    o.schur_interior_block_size=3;InterfaceSchur exact(A,o);
    check(exact.block_count()==1&&exact.dropped_entries()==0,"exact retained Schur");
    auto y=exact.apply(mul(A,x));for(std::size_t i=0;i<x.size();++i)near(y[i],x[i],3e-14,"exact Schur");
    o.schur_retained_junctions={4,4};bool refused=false;
    try{InterfaceSchur invalid(A,o);}catch(const std::invalid_argument&){refused=true;}
    check(refused,"duplicate retained junction");
    o.schur_retained_junctions={0};
    refused=false;try{InterfaceSchur invalid(from_dense({{1,1},{1,1}}),o);}catch(const TrialFailure&){refused=true;}
    check(refused,"singular Schur complement rejected");
    // Exercise row permutations and an unsymmetric factor.
    SmallLU lu({{0,2,1},{1,1,0},{4,0,2}});
    auto l=lu.solve({5,3,14});near(l[0],2,1e-14,"pivot x0");near(l[1],1,1e-14,"pivot x1");near(l[2],3,1e-14,"pivot x2");
    std::cout<<"approximate Schur original-matrix GMRES iterations="<<it<<'\n';
}
// Full monolithic algebra for a passive network, independently assembled
// in chamber pressure + junction pressure variables. No production solver
// residual, Jacobian, or Schur factor enters this oracle.
Vector monolithic(std::size_t n,double h,const Vector& old){
    const std::size_t m=n-1,N=n+m;const double gr=1./1e8,gl=1./2e7,gd=1./3e7,C=1./1e8;
    Matrix A(N,Vector(N+1));
    for(std::size_t j=0;j<n;++j){A[j][j]=gr;A[j][N]=gr*(6000+100*j);}
    for(std::size_t k=0;k<m;++k){
        const auto s=n+k;A[k][k]+=gl;A[k][s]-=gl;A[k+1][k+1]+=gd;A[k+1][s]-=gd;
        A[s][s]=C/h+gl+gd;A[s][k]=-gl;A[s][k+1]=-gd;A[s][N]=C/h*old[k];
    }
    // Independent Gauss-Jordan elimination on a small full system.
    for(std::size_t k=0;k<N;++k){
        auto p=k;for(std::size_t i=k+1;i<N;++i)if(std::abs(A[i][k])>std::abs(A[p][k]))p=i;
        check(std::abs(A[p][k])>1e-20,"singular monolithic oracle");std::swap(A[p],A[k]);
        const double pivot=A[k][k];for(std::size_t j=k;j<=N;++j)A[k][j]/=pivot;
        for(std::size_t i=0;i<N;++i)if(i!=k){
            const double f=A[i][k];for(std::size_t j=k;j<=N;++j)A[i][j]-=f*A[k][j];
        }
    }
    Vector x(N);for(std::size_t i=0;i<N;++i)x[i]=A[i][N];return x;
}
Coupler chain(std::size_t n){
    std::vector<std::unique_ptr<Model>> m;std::vector<Junction> j(n);
    for(std::size_t i=0;i<n;++i){
        j[i].name="node"+std::to_string(i);j[i].initial_pressure_pa=8000.;
        m.push_back(std::make_unique<Resistor>(1e8,6000+100*i));j[i].ports.push_back({i,0});
    }
    for(std::size_t i=1;i<n;++i){
        const auto k=m.size();m.push_back(std::make_unique<Chamber>(2e7,3e7,1e8,1e8,1.,80e-6));
        j[i-1].ports.push_back({k,0});j[i].ports.push_back({k,1});
    }
    return Coupler(std::move(m),std::move(j));
}
void coupled(){
    constexpr std::size_t n=32;
    auto dense=chain(n),sparse=chain(n),schur=chain(n);
    Options d;d.abs_flow_tol=1e-14;d.rel_flow_tol=1e-10;auto s=d;s.linear_solver=LinearSolver::sparse_gmres;
    auto p=s;p.sparse_preconditioner=SparsePreconditioner::interface_schur;p.schur_interior_block_size=1;
    for(std::size_t j=1;j<n;j+=2)p.schur_retained_junctions.push_back(j);
    Vector old(n-1,8000.);
    for(double h:{.01,.007,.013}){
        const auto ref=monolithic(n,h,old);
        const auto a=dense.step(h,d),b=sparse.step(h,s),c=schur.step(h,p);
        for(std::size_t j=0;j<n;++j){
            near(a.pressure_pa[j],ref[j],1e-9,"dense vs unreduced monolithic circuit");
            near(b.pressure_pa[j],ref[j],1e-9,"Jacobi GMRES vs monolithic");
            near(c.pressure_pa[j],ref[j],1e-9,"Schur GMRES vs monolithic");
        }
        for(std::size_t j=0;j<n-1;++j){
            old[j]=ref[n+j];
            const auto& z=dynamic_cast<const Chamber&>(schur.model(n+j));
            near(z.pressure_pa(schur.time_s()),old[j],1e-9,"monolithic internal storage pressure");
        }
        check(c.linear_iterations>0&&c.linear_iterations<b.linear_iterations,"exact chain Schur should reduce GMRES iterations");
        std::cout<<"32 junction + 31 storage monolithic reference: Jacobi "<<b.linear_iterations
                 <<", Schur "<<c.linear_iterations<<" linear iterations\n";
    }
    auto bad=p;bad.schur_retained_junctions={n};const auto time=schur.time_s();
    bool refused=false;try{schur.step(.01,bad);}catch(const std::invalid_argument&){refused=true;}
    check(refused&&schur.time_s()==time,"invalid retained set rejected before trial");
}
void inexact(){
    auto reference=chain(32),candidate=chain(32);Options d;d.abs_flow_tol=1e-14;d.rel_flow_tol=1e-10;
    auto o=d;o.linear_solver=LinearSolver::sparse_gmres;o.inexact_newton=true;
    o.forcing_max=.1;
    const auto a=reference.step(.01,d),b=candidate.step(.01,o);
    check(!b.forcing_targets.empty()&&b.forcing_targets.size()==b.newton_iterations&&
        b.forcing_targets.size()==b.achieved_linear_relative_residuals.size(),"inexact Newton receipts missing");
    for(std::size_t i=0;i<b.forcing_targets.size();++i)
        check(b.achieved_linear_relative_residuals[i]<=b.forcing_targets[i]&&b.forcing_targets[i]<=o.forcing_max,
            "inexact true residual bound");
    for(std::size_t i=0;i<a.pressure_pa.size();++i)near(a.pressure_pa[i],b.pressure_pa[i],2e-9,"inexact vs dense solution");
    auto bad=d;bad.inexact_newton=true;bool refused=false;
    const auto t=candidate.time_s();try{candidate.step(.01,bad);}catch(const std::invalid_argument&){refused=true;}
    check(refused&&candidate.time_s()==t,"invalid dense forcing accepted");
    std::cout<<"Inexact Newton: "<<b.newton_iterations<<" nonlinear steps, "<<b.linear_iterations
             <<" linear iterations, strict retries "<<b.inexact_linear_retries<<'\n';
}
int main()try{factors();coupled();inexact();return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
