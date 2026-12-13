#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace eon::cardio;
using namespace eon::cardio::coupling;
namespace {
Node port(const std::string& name,double p){Node n;n.name=name;n.activation=Activation::pressure;n.pext=p;return n;}
Node storage(const std::string& name,Activation a,double ep,double ea,double v){Node n;n.name=name;n.activation=a;n.ep=ep;n.ea=ea;n.vinit=v;return n;}
Branch link(const std::string& name,const std::string& from,const std::string& to,double r,bool valve=false){Branch b;b.name=name;b.from=from;b.to=to;b.r=r;b.valve=valve;return b;}
Config heart(bool rk){
    Config c;c.rk4=rk;c.hr=75;
    // Based on upstream examples/compose.cpp, replacing the systemic 0D
    // arteries and veins by two independently advanced reference tubes.
    c.nodes={port("AO",80),port("VC",6.9),storage("LA",Activation::atrium,.25,.25,16),
        storage("LV",Activation::ventricle,.056,2.87,125),storage("RA",Activation::atrium,.13,.13,25),
        storage("RV",Activation::ventricle,.05,.48,130),storage("PA",Activation::passive,1./3,0,33),
        storage("PV",Activation::passive,1./20,0,170)};
    c.branches={link("MV","LA","LV",.006,true),link("AV","LV","AO",.010,true),
        link("TV","RA","RV",.006,true),link("PValve","RV","PA",.010,true),
        link("lung","PA","PV",.08),link("pulmonary_return","PV","LA",.015),link("return","VC","RA",.02)};
    return c;
}
Config bed(bool rk){Config c;c.rk4=rk;c.nodes={port("SA",80),storage("bed",Activation::passive,1./.35,0,21),port("SV",6.9)};
    c.branches={link("bed.in","SA","bed",.18),link("bed.out","bed","SV",.70)};return c;}
void run(bool rk){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(heart(rk),std::vector<std::string>{"AO","VC"},.0001));
    m.push_back(std::make_unique<LinearTube>(.3,4e-4,1060,5.,30,80*pa_per_mmhg));
    m.push_back(std::make_unique<Cardio0DAdapter>(bed(rk),std::vector<std::string>{"SA","SV"},.0001));
    m.push_back(std::make_unique<LinearTube>(.3,5e-4,1060,3.,30,6.9*pa_per_mmhg));
    Coupler c(std::move(m),{{"aorta",{{0,0},{1,0}},80*pa_per_mmhg},{"artery_bed",{{1,1},{2,0}},80*pa_per_mmhg},
        {"bed_vein",{{2,1},{3,0}},6.9*pa_per_mmhg},{"venous_return",{{3,1},{0,1}},6.9*pa_per_mmhg}});
    auto storage_change=[&](){return Vector{dynamic_cast<const Cardio0DAdapter&>(c.model(0)).storage_change_m3(),
        dynamic_cast<const LinearTube&>(c.model(1)).storage_change_m3(),dynamic_cast<const Cardio0DAdapter&>(c.model(2)).storage_change_m3(),
        dynamic_cast<const LinearTube&>(c.model(3)).storage_change_m3()};};
    Options o;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-10;double max_balance=0,max_drift=0,max_junction=0,stroke=0;
    for(int k=0;k<800;++k){auto old=storage_change();auto r=c.step(.001,o);auto next=storage_change();double total=0;
        for(std::size_t i=0;i<next.size();++i){const double v=r.inward_volume_m3[i][0]+r.inward_volume_m3[i][1];
            max_balance=std::max(max_balance,std::abs(next[i]-old[i]-v));total+=next[i];}
        for(double v:r.junction_volume_residual_m3)max_junction=std::max(max_junction,std::abs(v));
        max_drift=std::max(max_drift,std::abs(total));stroke-=r.inward_volume_m3[0][0];
        for(std::size_t i:{0,2})if(dynamic_cast<const Cardio0DAdapter&>(c.model(i)).other_external_inward_m3()!=0)throw std::runtime_error("Unexpected external reservoir");
    }
    std::cout<<std::setprecision(12)<<(rk?"RK4":"BE")<<" native 0D closed loop: max_domain_m3="<<max_balance<<" max_total_m3="<<max_drift<<" max_junction_m3="<<max_junction<<" aortic_ejected_ml="<<stroke/m3_per_ml<<'\n';
    if(!(std::isfinite(max_balance)&&max_balance<1e-10&&max_drift<1e-9&&max_junction<1e-12&&stroke>0))
        throw std::runtime_error("Native 0D closed-loop conservation/ejection failed");
}
}
int main()try{run(false);run(true);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
