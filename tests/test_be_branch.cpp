#include "be_branch.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
using eon::cardio::coupling::detail::BeBranch;
void require(bool ok,const char* label){if(!ok)throw std::runtime_error(label);}
int main()try{
    std::size_t cases=0,derivatives=0;
    double worst_residual=0.,worst_direction=0.;
    for(bool diode:{false,true})for(double inertia:{0.,.5,10.,100.})
    for(double R:{.1,1.,4.})for(double K:{0.,.04,1.5})
    for(double p:{-40.,-3.,0.,5.,30.})for(double old:{0.,.2,3.}){
        const BeBranch b{inertia,R+inertia,K,diode};
        const double z=p+inertia*old,q=b.eliminated(p,old);
        const double f=(R+inertia)*q+K*q*std::abs(q)-(diode?std::max(0.,z):z);
        worst_residual=std::max(worst_residual,std::abs(f));
        require(std::abs(f)<=1e-11*std::max(1.,std::abs(z)),"independent momentum polynomial");
        require(!diode||q>=0.,"unilateral flow");
        if(diode&&z<=0.)require(q==0.,"exact closure");
        // Arbitrary off-root state, with independent pressure/history/current-flow directions.
        const double x=q+.31,dp=.17,prev=-.09,dq=.23,h=1e-5;
        if(!diode||std::abs(z)>1e-3){
            const double fd=(b.residual(p+h*dp,old+h*prev,x+h*dq)-b.residual(p-h*dp,old-h*prev,x-h*dq))/(2*h);
            const double analytic=b.action(dp,prev,dq,b.slope(x),b.conducting(p,old));
            worst_direction=std::max(worst_direction,std::abs(fd-analytic));
            require(std::abs(fd-analytic)<=2e-7*std::max(1.,std::abs(analytic)),"branch directional action");
            ++derivatives;
        }
        ++cases;
    }
    const BeBranch valve{10.,10.5,.08,true};
    require(valve.eliminated(-2.,4.)>0.,"inertia sustains flow against reverse pressure");
    require(valve.eliminated(-50.,4.)==0.,"inertial closure");
    require(!valve.conducting(-40.,4.),"closed derivative at tie");
    require(valve.action(-1.,0.,0.,valve.slope(0.),false)==0.,"closed one-sided derivative");
    require(valve.eliminated(25.,0.)>0.,"reopening");
    bool rejected=false;try{BeBranch{0.,0.,1.,false}.eliminated(1.,0.);}catch(const std::runtime_error&){rejected=true;}
    require(rejected,"invalid damping must fail closed");
    std::cout<<"cases="<<cases<<" directional_checks="<<derivatives<<" max_polynomial_residual="<<worst_residual<<" max_directional_difference="<<worst_direction<<'\n';
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
