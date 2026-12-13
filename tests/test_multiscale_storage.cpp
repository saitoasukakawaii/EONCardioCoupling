#include <eoncardiocoupling/storage_port.hpp>
#include <eoncardio0d/cardio.hpp>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace eon::cardio::coupling;
void require(bool b,const char* m){if(!b)throw std::runtime_error(m);}
void test(eon::cardio::Activation native,StorageActivation activation,double ea){
    using namespace eon::cardio;
    Config cfg;cfg.hr=75.;
    Node n;n.name="store";n.ep=.07;n.ea=ea;n.v0=5.;n.vinit=120.;n.activation=native;
    Node r;r.name="reservoir";r.activation=Activation::pressure;r.pext=75.;
    Branch b;b.name="branch";b.from="reservoir";b.to="store";b.r=1.;
    cfg.nodes={n,r};cfg.branches={b};
    Network net(cfg);auto state=net.initial();
    PressureStorage port(n.ep,n.ea,n.v0,n.vinit,cfg.hr,activation);
    require(std::abs(state.p[0]*pa_per_mmhg-port.pressure_pa())<1e-8,"native initial pressure");
    constexpr int steps=400;
    for(int k=1;k<=steps;++k){
        const double t=.8*(k-1)/steps,end=.8*k/steps,h=end-t;
        auto next=net.step(end,h,state);
        const double p=next.p[0]*pa_per_mmhg;
        auto clone=port.clone();
        const auto out=port.advance(t,h,{p});
        require(std::abs(port.volume_m3()-next.v[0]*m3_per_ml)<2e-12,"native storage volume");
        require(std::abs(out[0]-h*next.q[0]*m3_per_ml)<2e-12,"native branch volume balance");
        const auto jac=clone->volume_jacobian(t,h,{{p},{p},Waveform::held});
        auto a=clone->clone(),z=clone->clone();
        const double fd=(a->advance(t,h,{p+.01})[0]-z->advance(t,h,{p-.01})[0])/.02;
        require(std::abs(fd-jac[0][0])<1e-14,"direct storage tangent");
        state=std::move(next);
    }
}
int main()try{
    test(eon::cardio::Activation::passive,StorageActivation::passive,0.);
    test(eon::cardio::Activation::atrium,StorageActivation::liang_atrium,.25);
    test(eon::cardio::Activation::ventricle,StorageActivation::liang_ventricle,2.43);
    std::cout<<"DIRECT_STORAGE_NATIVE_BE_PASS\n";
    return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}
