#pragma once
#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <limits>
#include <iostream>
#include <numeric>
using namespace eon::cardio;
using namespace eon::cardio::coupling;
namespace native_fixture {
inline Node reservoir(std::string n,double p){Node x;x.name=std::move(n);x.activation=Activation::pressure;x.pext=p;return x;}
inline Node storage(std::string n,double p,double e,Activation a=Activation::passive,double ea=0){
    Node x;x.name=std::move(n);x.ep=e;x.ea=ea;x.activation=a;x.v0=20.;x.vinit=p/e+x.v0;return x;
}
inline Branch edge(std::string n,std::string a,std::string b,double r,bool valve=false){
    Branch x;x.name=std::move(n);x.from=std::move(a);x.to=std::move(b);x.r=r;x.valve=valve;return x;
}
// Synthetic benchmark, port and compliance values derived from the upstream
// native 1D two-cycle benchmark, not a calibrated physiological model.
inline Config heart(){
    Config c;c.hr=75;
    c.nodes={storage("LA",8,.15,Activation::atrium,.1),storage("LV",8,.12,Activation::ventricle,1.5),
             storage("RA",5,.12,Activation::atrium,.08),storage("RV",5,.1,Activation::ventricle,.5),
             storage("AO",10000/pa_per_mmhg,.8),storage("PA",15,.2),
             reservoir("Ain",10000/pa_per_mmhg),reservoir("Vout",1000/pa_per_mmhg)};
    c.branches={edge("MV","LA","LV",.03,true),edge("AV","LV","AO",.03,true),edge("TV","RA","RV",.03,true),
                edge("PV","RV","PA",.03,true),edge("lung","PA","LA",.15),edge("aIn","AO","Ain",.1),
                edge("vOut","Vout","RA",.1)};
    return c;
}
inline Config bed(){
    Config c;c.hr=75;
    c.nodes={reservoir("Aout",10000/pa_per_mmhg),storage("BED",10000/pa_per_mmhg,.3),
             storage("SV",1000/pa_per_mmhg,.1),reservoir("Vin",1000/pa_per_mmhg)};
    c.branches={edge("aOut","Aout","BED",.1),edge("micro","BED","SV",1.),edge("vIn","SV","Vin",.1)};return c;
}
inline auto native_network(){
    return std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 20, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)"));
}
inline void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}

inline Coupler make_coupler(){
    auto net=native_network();
    require(net->ports().size()==4,"expected four native ports");
    for(std::size_t k=0;k<4;++k)require(net->ports()[k].node==k+1,"native topology mapping");
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(heart(),std::vector<std::string>{"Ain","Vout"},.0002));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    m.push_back(std::make_unique<Cardio0DAdapter>(bed(),std::vector<std::string>{"Aout","Vin"},.0002));
    return Coupler(std::move(m),{{"aorta",{{0,0},{1,0}},10000},{"distal_artery",{{1,1},{2,0}},10000},
       {"proximal_vein",{{2,1},{1,2}},1000},{"venous_return",{{1,3},{0,1}},1000}});
}
}
