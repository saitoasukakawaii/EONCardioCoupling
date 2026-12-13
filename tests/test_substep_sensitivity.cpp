#include <eoncardiocoupling/substep_sensitivity.hpp>
#include <iostream>
using namespace eon::cardio::coupling;
using namespace eon::cardio::coupling::sensitivity;
// Independent nonlinear discrete map with state-dependent duration and
// pressure sampling. Clock is part of the extended state.
Direction primal(Vector x,const Vector& p,std::vector<Substep>* receipt=nullptr){
    Vector vol(1);
    for(int k=0;k<4;++k){
        const double a=x[0],t=x[1],z=p[0];
        const double h=.1+.01*a+.005*z,ps=(t+.5*h)*z+.2*a;
        const double f=a+ h*(ps-a*a),g=h*(ps+.3*a);
        if(receipt){
            Substep s;
            s.F_x=[=](const Vector& v){return Vector{(1-2*h*a)*v[0],v[1]};};
            s.F_p=[=](const Vector& v){return Vector{h*v[0],0.};};
            s.G_x=[=](const Vector& v){return Vector{.3*h*v[0]};};
            s.G_p=[=](const Vector& v){return Vector{h*v[0]};};
            s.pressure_x=[=](const Vector& v){return Vector{(.2+.005*z)*v[0]+z*v[1]};};
            s.pressure_endpoint=[=](const Vector& v){return Vector{(t+.5*h+.0025*z)*v[0]};};
            s.duration_x=[](const Vector& v){return .01*v[0];};
            s.duration_endpoint=[](const Vector& v){return .005*v[0];};
            s.F_h={ps-a*a,1.};s.G_h={ps+.3*a};
            receipt->push_back(std::move(s));
        }
        x={f,t+h};vol[0]+=g;
    }
    return {x,vol};
}
void near(double x,double y){
    if(!std::isfinite(x)||std::abs(x-y)>2e-9*(1+std::abs(y)))throw std::runtime_error("Substep chain rule differs from independent nonlinear map");
}
int main()try{
    std::vector<Substep> steps;const Vector x{.8,.1},p{1.2};
    primal(x,p,&steps);
    const Vector dx{.17,-.12},dp{.53};
    const auto d=propagate(steps,dx,dp,1);
    for(double eps:{1e-4,1e-5}){
        Vector lo=x,hi=x;for(std::size_t i=0;i<x.size();++i){lo[i]-=eps*dx[i];hi[i]+=eps*dx[i];}
        auto a=primal(lo,{p[0]-eps*dp[0]}),b=primal(hi,{p[0]+eps*dp[0]});
        for(std::size_t i=0;i<x.size();++i)near(d.state[i],(b.state[i]-a.state[i])/(2*eps));
        near(d.exchange[0],(b.exchange[0]-a.exchange[0])/(2*eps));
    }
    bool rejected=false;steps[1].F_p=[](const Vector&){return Vector{};};
    try{propagate(steps,dx,dp,1);}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected)throw std::runtime_error("Malformed substep derivative accepted");
    std::cout<<"State, clock, sampled pressure, duration and cumulative exchange chain rule verified\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
