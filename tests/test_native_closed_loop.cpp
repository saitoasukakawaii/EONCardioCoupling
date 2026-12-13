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
namespace {
Node reservoir(std::string n,double p){Node x;x.name=std::move(n);x.activation=Activation::pressure;x.pext=p;return x;}
Node storage(std::string n,double p,double e,Activation a=Activation::passive,double ea=0){
    Node x;x.name=std::move(n);x.ep=e;x.ea=ea;x.activation=a;x.v0=20.;x.vinit=p/e+x.v0;return x;
}
Branch edge(std::string n,std::string a,std::string b,double r,bool valve=false){
    Branch x;x.name=std::move(n);x.from=std::move(a);x.to=std::move(b);x.r=r;x.valve=valve;return x;
}
// Synthetic benchmark, port and compliance values derived from the upstream
// native 1D two-cycle benchmark, not a calibrated physiological model.
Config heart(){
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
Config bed(){
    Config c;c.hr=75;
    c.nodes={reservoir("Aout",10000/pa_per_mmhg),storage("BED",10000/pa_per_mmhg,.3),
             storage("SV",1000/pa_per_mmhg,.1),reservoir("Vin",1000/pa_per_mmhg)};
    c.branches={edge("aOut","Aout","BED",.1),edge("micro","BED","SV",1.),edge("vIn","SV","Vin",.1)};return c;
}
auto native_network(){
    return std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 20, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)"));
}
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
}
int main(int argc,char** argv)try{
    if(argc>2)throw std::invalid_argument("usage: test_native_closed_loop [evidence.csv]");
    std::ofstream raw;
    if(argc==2){raw.open(argv[1]);if(!raw)throw std::runtime_error("Cannot open native evidence CSV");
        raw<<std::setprecision(17)<<"t0,t1,v0_before,v1_before,v2_before,v0_after,v1_after,v2_after,h_Ain,h_Vout,artery_in,artery_out,vein_in,vein_out,b_Aout,b_Vin,p_aorta,p_distal,p_proxvein,p_return,rejected\n";
    }
    auto net=native_network();require(net->ports().size()==4,"expected four native ports");
    for(std::size_t k=0;k<4;++k)require(net->ports()[k].node==k+1,"native topology mapping");
    const double initial_native=net->volume();
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(heart(),std::vector<std::string>{"Ain","Vout"},.0002));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    m.push_back(std::make_unique<Cardio0DAdapter>(bed(),std::vector<std::string>{"Aout","Vin"},.0002));
    Coupler c(std::move(m),{{"aorta",{{0,0},{1,0}},10000},{"distal_artery",{{1,1},{2,0}},10000},
       {"proximal_vein",{{2,1},{1,2}},1000},{"venous_return",{{1,3},{0,1}},1000}});
    auto inventory=[&](){
        return Vector{dynamic_cast<const Cardio0DAdapter&>(c.model(0)).storage_change_m3(),
            dynamic_cast<const Cardio1DAdapter&>(c.model(1)).network().volume()-initial_native,
            dynamic_cast<const Cardio0DAdapter&>(c.model(2)).storage_change_m3()};
    };
    Options o;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;o.flow_scale_m3_s=1e-5;
    double max_domain=0,max_total=0,max_junction=0,arterial=0,venous=0;
    std::size_t steps=0,rejected=0;
    // One complete cardiac period. The native adapter performs its own CFL
    // subcycling and returns the actual finite-volume integrated exchange.
    // Indexed endpoints avoid accumulating roundoff into a final near-zero
    // BE interval. Retried steps still land on the same phase boundary.
    constexpr std::size_t windows=2000;
    for(std::size_t k=0;k<windows;++k){
      const double target=.8*(static_cast<double>(k+1)/windows);
      while(c.time_s()<target){
        require(steps<10000,"native closed-loop accepted-step limit");
        auto old=inventory();const double dt=target-c.time_s();
        auto r=c.step_with_retry(dt,std::min(dt,1e-9),o,18);++steps;rejected+=r.rejected_steps;
        require(r.end_s<=target,"native phase overshoot");
        auto next=inventory();
        for(std::size_t i=0;i<next.size();++i){
            const auto& v=r.inward_volume_m3[i];
            max_domain=std::max(max_domain,std::abs(next[i]-old[i]-std::accumulate(v.begin(),v.end(),0.)));
        }
        max_total=std::max(max_total,std::abs(std::accumulate(next.begin(),next.end(),0.)));
        for(double v:r.junction_volume_residual_m3)max_junction=std::max(max_junction,std::abs(v));
        arterial+=r.inward_volume_m3[1][0];venous-=r.inward_volume_m3[1][3];
        require(dynamic_cast<const Cardio1DAdapter&>(c.model(1)).network().time()==c.time_s(),"native clock mismatch");
        if(raw.is_open()){
            raw<<r.start_s<<','<<r.end_s;
            for(double v:old)raw<<','<<v;
            for(double v:next)raw<<','<<v;
            for(const auto& v:r.inward_volume_m3)for(double x:v)raw<<','<<x;
            for(double x:r.pressure_pa)raw<<','<<x;
            raw<<','<<r.rejected_steps<<'\n';
        }
      }
    }
    if(raw.is_open()){raw.close();require(bool(raw),"native evidence write failed");}
    require(c.time_s()==.8 && steps>100,"incomplete native closed-loop interval");
    require(std::isfinite(max_domain)&&max_domain<1e-12&&max_total<1e-10&&max_junction<1e-12,"native closed-loop mass balance");
    require(arterial>0&&venous>0,"expected positive net arterial and venous transport");
    std::cout<<std::setprecision(16)<<"native 0D/1D closed loop: steps="<<steps<<" rejected="<<rejected
             <<" max_domain_m3="<<max_domain<<" max_total_m3="<<max_total<<" max_junction_m3="<<max_junction
             <<" arterial_ml="<<arterial/m3_per_ml<<" venous_ml="<<venous/m3_per_ml<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
