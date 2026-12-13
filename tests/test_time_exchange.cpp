#include <eoncardiocoupling/time_exchange.hpp>
#include <iostream>
#include <cmath>
using namespace eon::cardio::coupling::temporal;
void near(double a,double b,double tol,const char* text){
    if(!std::isfinite(a)||std::abs(a-b)>tol*(1+std::abs(b)))throw std::runtime_error(text);
}
int main()try{
    // z(t)=t^2, z'=2t. Supply exact accepted two-step history.
    double t=.1,previous=.1;IntegralHistory old{.01,.2};
    for(double h:{.15,.075,.12,.06}){
        const double q=2*(t+h);auto x=bdf2(h,previous,q,old);
        near(x.increment,(t+h)*(t+h)-t*t,2e-15,"variable-step BDF2 quadratic integral");
        near(x.rate,q,0,"BDF2 endpoint rate");
        old={x.increment,x.rate};previous=h;t+=h;
    }
    near(bdf2(.1,0.,2.,{}).increment,.2,0,"BDF2 BE startup");
    // q evaluated at alpha_f t, while the algorithmic rate uses alpha_m.
    // For a linear q the composite increments have second-order error.
    for(double rho:{0.,.5,1.}){
        const double am=(3-rho)/(2*(1+rho)),af=1/(1+rho),g=.5+am-af;
        double prior=0.;
        for(int n:{20,40,80}){
            const double h=1./n;double sum=0.;IntegralHistory history{0.,1.};
            for(int k=0;k<n;++k){
                const auto a=generalized_alpha(h,std::exp((k+af)*h),am,g,history);
                sum+=a.increment;history={a.increment,a.rate};
            }
            const double e=std::abs(sum-std::expm1(1.));
            if(prior>0&&prior/e<3.6)throw std::runtime_error("generalized-alpha integral is not second order");
            prior=e;
        }
    }
    // Both signs and history dependence, independently reconstructed.
    auto a=generalized_alpha(.2,-3.,.8,.65,{.1,2.});
    near(a.rate,( -3.-.2*2.)/.8,1e-15,"signed alpha rate");
    near(a.increment,.2*(.35*2.+.65*a.rate),1e-15,"signed alpha increment");
    bool rejected=false;try{bdf2(.3,.1,1.,{});}catch(const std::invalid_argument&){rejected=true;}
    if(!rejected)throw std::runtime_error("BDF2 ratio limit not enforced");
    std::cout<<"BE startup, variable-step BDF2 quadratic, generalized-alpha second-order integral, signed history and ratio limit passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
