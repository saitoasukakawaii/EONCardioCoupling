#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <cmath>
#include <functional>

namespace eon::cardio::coupling::sensitivity {
// One frozen discrete substep linearization of x'=F(x,p,h), v=G(x,p,h).
// The caller differentiates its native FV flux, limiter, state history,
// pressure sampling and selected CFL branch. Extended x can include time.
// No assumption that substep durations or stage pressures are constant.
using Action=std::function<Vector(const Vector&)>;
struct Substep {
    Action F_x,F_p,G_x,G_p;
    Action pressure_x,pressure_endpoint;
    std::function<double(const Vector&)> duration_x,duration_endpoint;
    Vector F_h,G_h;
};
struct Direction {
    Vector state, exchange;
};
inline void finite(const Vector& v){
    for(double x:v)if(!std::isfinite(x))throw TrialFailure("Nonfinite substep sensitivity");
}
inline Vector call(const Action& f,const Vector& x,std::size_t n){
    if(!f)throw std::invalid_argument("Missing substep tangent callback");
    auto v=f(x);if(v.size()!=n)throw std::invalid_argument("Substep tangent shape");
    finite(v);return v;
}
inline Direction propagate(const std::vector<Substep>& steps,Vector initial_state,
                            const Vector& endpoint,std::size_t exchanges){
    if(steps.empty()||initial_state.empty()||endpoint.empty()||!exchanges)
        throw std::invalid_argument("Empty substep sensitivity window");
    finite(initial_state);finite(endpoint);
    const auto n=initial_state.size(),m=endpoint.size();
    Direction out{std::move(initial_state),Vector(exchanges)};
    for(const auto& step:steps){
        if(!step.duration_x||!step.duration_endpoint||step.F_h.size()!=n||step.G_h.size()!=exchanges)
            throw std::invalid_argument("Invalid substep duration derivative contract");
        finite(step.F_h);finite(step.G_h);
        auto dp=call(step.pressure_x,out.state,m);
        const auto pe=call(step.pressure_endpoint,endpoint,m);
        for(std::size_t i=0;i<m;++i)dp[i]+=pe[i];
        finite(dp);
        const double dh=step.duration_x(out.state)+step.duration_endpoint(endpoint);
        if(!std::isfinite(dh))throw TrialFailure("Nonfinite substep duration sensitivity");
        auto next=call(step.F_x,out.state,n);
        const auto fp=call(step.F_p,dp,n);
        auto g=call(step.G_x,out.state,exchanges);
        const auto gp=call(step.G_p,dp,exchanges);
        for(std::size_t i=0;i<n;++i)next[i]+=fp[i]+step.F_h[i]*dh;
        for(std::size_t i=0;i<exchanges;++i)out.exchange[i]+=g[i]+gp[i]+step.G_h[i]*dh;
        finite(next);finite(out.exchange);out.state.swap(next);
    }
    return out;
}
}
