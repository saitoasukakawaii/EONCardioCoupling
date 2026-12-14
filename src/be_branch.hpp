#pragma once
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace eon::cardio::coupling::detail {
// Native BE branch: (R+L/dt)*q + K*q*abs(q) = z, where
// z=dp+(L/dt)*q_old. A diode replaces z by max(0,z).
struct BeBranch {
    double inertia, damping, loss;
    bool diode;
    double drive(double dp,double old_q)const{return dp+inertia*old_q;}
    bool conducting(double dp,double old_q)const{return !diode||drive(dp,old_q)>0.;}
    double residual(double dp,double old_q,double q)const{
        const double z=drive(dp,old_q);
        return damping*q+loss*q*std::abs(q)-(diode?std::max(0.,z):z);
    }
    double slope(double q)const{return damping+2.*loss*std::abs(q);}
    double action(double dp,double old_q,double q,double diagonal,bool open)const{
        return diagonal*q-(open?drive(dp,old_q):0.);
    }
    double eliminated(double dp,double old_q)const{
        const double z=drive(dp,old_q);
        if(!std::isfinite(z)||!std::isfinite(damping)||!(damping>0.)||
           !std::isfinite(loss)||loss<0.)throw std::runtime_error("Invalid BE branch coefficients or drive");
        if(diode&&z<=0.)return 0.;
        const double q=loss==0.?z/damping:
            z/(.5*damping+std::hypot(.5*damping,std::sqrt(loss)*std::sqrt(std::abs(z))));
        const double tangent=1./slope(q);
        if(!std::isfinite(q)||!std::isfinite(tangent)||!(tangent>0.))
            throw std::runtime_error("Invalid BE branch eliminated flow");
        return q;
    }
};
}
