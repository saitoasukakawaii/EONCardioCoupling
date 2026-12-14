#pragma once
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

// Test-only indexed clock grid: never accumulate a nominal step to a phase.
namespace native_phase_grid {
inline std::vector<double> targets(double start,double end,double max_h,double min_h){
    if(!std::isfinite(start)||!std::isfinite(end)||!std::isfinite(max_h)||!std::isfinite(min_h)||
       start<0.||end<=start||min_h<=0.||max_h<min_h)
        throw std::invalid_argument("Invalid native qualification phase interval");
    const double span=end-start;
    const double count=std::max(1.,std::ceil(span/max_h));
    if(!std::isfinite(count)||count>1000000.)throw std::invalid_argument("Native phase grid bound");
    const auto n=static_cast<std::size_t>(count);
    const double slack=16*std::numeric_limits<double>::epsilon()*std::max(end,max_h);
    std::vector<double> out;out.reserve(n);
    double previous=start;
    for(std::size_t k=1;k<=n;++k){
        const double next=k==n?end:start+span*(double(k)/double(n));
        const double h=next-previous;
        if(!std::isfinite(h)||h<min_h||h>max_h+slack||previous+h!=next)
            throw std::invalid_argument("Unrepresentable or microscopic native phase step");
        out.push_back(next);previous=next;
    }
    return out;
}
// Executed before any native numerical work, and independently compilable.
inline std::size_t self_test(){
    std::size_t steps=0;
    double start=0.;
    for(double end:{.08,.24,.44,.68,.8,1.2,1.6}){
        const auto grid=targets(start,end,.0004,1e-9);
        if(grid.empty()||grid.back()!=end)throw std::runtime_error("Phase endpoint not exact");
        double t=start;
        for(double next:grid){
            const double h=next-t;
            if(h<.00039||h>.00040000000001||t+h!=next)
                throw std::runtime_error("Unexpected phase remainder");
            t+=h;++steps;
        }
        if(t!=end)throw std::runtime_error("Indexed native phase clock mismatch");
        start=end;
    }
    bool refused=false;
    try{(void)targets(.08,.08+1e-12,.0004,1e-9);}catch(const std::invalid_argument&){refused=true;}
    if(!refused)throw std::runtime_error("Microscopic phase interval not rejected");
    return steps;
}
}
