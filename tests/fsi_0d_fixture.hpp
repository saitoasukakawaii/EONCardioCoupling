#pragma once
#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <cmath>
#include <stdexcept>
namespace fsi_fixture {
using namespace eon::cardio::coupling;
// Synthetic low-pressure SI-scaled elastic storage. The original fixture's
// E=1e-8 and R=1e-8 mmHg-based coefficients made the BE residual depend on
// pressure subtraction below the native absolute flow Newton tolerance.
// These are deliberately not physiological parameters. They give a resolved
// pressure/volume response without altering the production solver tolerance.
inline eon::cardio::Config reservoir(){
    using namespace eon::cardio;
    Config c;
    Node port;port.name="port";port.activation=Activation::pressure;port.pext=1./pa_per_mmhg;
    Node store;store.name="store";store.ep=2e-5;store.v0=1000.;store.vinit=store.v0+port.pext/store.ep;
    c.nodes={port,store};
    Branch b;b.name="link";b.from="store";b.to="port";b.r=1e-5;c.branches={b};return c;
}
inline void verify_pressure_perturbations(){
    const auto cfg=reservoir();
    constexpr double h=.002;
    for(double p:{1.,1.+1e-5,1.-1e-5,.2,.2+1e-5,.2-1e-5}){
        Cardio0DAdapter a(cfg,{"port"},h);
        const double E=cfg.nodes[1].ep,R=cfg.branches[0].r;
        double pressure=(cfg.nodes[1].vinit-cfg.nodes[1].v0)*E;
        const double boundary=p/pa_per_mmhg;
        double expected=0.;
        for(int j=0;j<2;++j){
            pressure=(pressure+h*E*boundary/R)/(1+h*E/R);
            expected+=h*(boundary-pressure)/R*m3_per_ml;
        }
        const auto v=a.advance(0,2*h,{p});
        if(v.size()!=1||std::abs(v[0]-expected)>2e-15||
           std::abs(a.state().p[1]-pressure)>1e-13||
           std::abs(a.storage_change_m3()-v[0])>2e-15)
            throw std::runtime_error("FSI synthetic 0D pressure-perturbation analytic mismatch");
    }
}
}
