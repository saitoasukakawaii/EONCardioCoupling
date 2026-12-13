#pragma once
#include <cmath>
#include <stdexcept>
#include <limits>

namespace eon::cardio::coupling::temporal {
// The increment is the change of an accumulated integral (volume or work).
// "rate" is its integration-algorithm endpoint derivative, not necessarily
// the independently observed endpoint flow of a generalized-alpha field.
struct IntegralHistory {double increment=0.,rate=0.;};
struct IntegralStep {double increment,rate;};
inline void validate(double h,double q,const IntegralHistory& old){
    if(!std::isfinite(h)||h<=0||!std::isfinite(q)||!std::isfinite(old.increment)||!std::isfinite(old.rate))
        throw std::invalid_argument("Invalid port integration history");
}
inline IntegralStep checked(double increment,double rate){
    if(!std::isfinite(increment)||!std::isfinite(rate))throw std::runtime_error("Nonfinite port integral");
    return {increment,rate};
}
inline IntegralStep be(double h,double q,const IntegralHistory& old={}){
    validate(h,q,old);return checked(h*q,q);
}
// Integrate z'=q with exactly the same variable-step BDF2 derivative
// mapping as the native FSI state. No trapezoidal surrogate.
inline IntegralStep bdf2(double h,double previous_h,double q,const IntegralHistory& old){
    validate(h,q,old);
    if(!std::isfinite(previous_h)||previous_h<0)throw std::invalid_argument("Invalid BDF2 history step");
    if(previous_h==0)return be(h,q,old);
    const double r=h/previous_h;
    if(!std::isfinite(r)||r>2*(1+8*std::numeric_limits<double>::epsilon()))
        throw std::invalid_argument("Port BDF2 step ratio exceeds 2");
    const double effective=h*(1+r)/(1+2*r),older=r*r/(1+2*r);
    return checked(effective*q+older*old.increment,q);
}
// z_{n+1}=z_n+h[(1-gamma) zdot_n+gamma zdot_{n+1}];
// q_stage=(1-alpha_m) zdot_n+alpha_m zdot_{n+1}.
// The stage flow is observed on the native alpha_f stage geometry.
inline IntegralStep generalized_alpha(double h,double q_stage,double alpha_m,double gamma,
                                      const IntegralHistory& old){
    validate(h,q_stage,old);
    if(!std::isfinite(alpha_m)||!std::isfinite(gamma)||alpha_m<=0||gamma<=0)
        throw std::invalid_argument("Invalid generalized-alpha port weights");
    const double rate=old.rate+(q_stage-old.rate)/alpha_m;
    const double change=h*((1-gamma)*old.rate+gamma*rate);
    return checked(change,rate);
}
}
