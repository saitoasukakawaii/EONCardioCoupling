#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <iostream>
#include <numeric>
#include <sstream>
using namespace eon::cardio::coupling;
void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
YAML::Node config(bool vein) {
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    if(vein){auto v=c["network"][0];v["vesselType"]="vein";v["Pd"]=0;v["Pext"]=66.661;v["Pinit"]=60.;}
    return c;
}
void native(bool vein) {
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein));
    const double p=vein?60.:10000.,dp=vein?0.02:10.,v0=net->volume();
    const double h=0.2*net->maxDt();
    Cardio1DAdapter a(std::move(net));
    auto rest=a.advance(0,h,{p,p});
    check(std::abs(rest[0])+std::abs(rest[1])<1e-15,"rest exchange");
    auto ramp_clone=a.clone(),mid_clone=a.clone();
    auto& ramp=dynamic_cast<Cardio1DAdapter&>(*ramp_clone);
    auto& mid=dynamic_cast<Cardio1DAdapter&>(*mid_clone);
    auto wr=ramp.advance_waveform(h,h,{{p,p},{p+2*dp,p-2*dp},Waveform::linear});
    auto wm=mid.advance(h,h,{p+dp,p-dp});
    for(std::size_t j=0;j<wr.size();++j)
        check(std::abs(wr[j]-wm[j])<1e-17,"single CFL window ramp midpoint");
    check(std::abs(ramp.network().volume()-mid.network().volume())<1e-17,"ramp state consistency");
    auto clone=a.clone();
    auto& b=dynamic_cast<Cardio1DAdapter&>(*clone);
    auto va=a.advance(h,h,{p+dp,p-dp});
    auto vb=b.advance(h,h,{p+dp,p-dp});
    check(va==vb && a.network().volume()==b.network().volume(),"deep snapshot replay");
    check(va[0]>0&&va[1]<0,"native signs");
    check(std::abs(a.network().volume()-v0-std::accumulate(va.begin(),va.end(),0.))<1e-15,"native balance");
    // Persistent state includes all saved FV arrays, face values and clock.
    Cardio1DAdapter resumed(std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein)));
    auto payload=a.checkpoint();resumed.restore_checkpoint(payload);
    check(resumed.checkpoint()==payload,"exact native checkpoint roundtrip");
    auto field_equal=[](const Cardio1DAdapter& x,const Cardio1DAdapter& y){
        const auto a=x.network().committedFields(),b=y.network().committedFields();
        if(a.size()!=b.size())return false;
        for(std::size_t i=0;i<a.size();++i)if(a[i].label!=b[i].label||a[i].area!=b[i].area||
            a[i].flow!=b[i].flow||a[i].previousArea!=b[i].previousArea)return false;
        return true;
    };
    check(field_equal(a,resumed),"restart physical fields");
    auto original=a.clone();auto& direct=dynamic_cast<Cardio1DAdapter&>(*original);
    for(int k=0;k<5;++k){auto time=direct.network().time();
        auto x=direct.advance(time,h,{p+dp,p-dp}),y=resumed.advance(time,h,{p+dp,p-dp});
        check(x==y&&field_equal(direct,resumed)&&direct.checkpoint()==resumed.checkpoint(),"restart continuation");
    }
    const auto saved=resumed.checkpoint();bool bad=false;
    try{resumed.restore_checkpoint(payload.substr(0,payload.size()/2));}catch(const std::invalid_argument&){bad=true;}
    check(bad&&resumed.checkpoint()==saved,"truncated restart rollback");
    auto altered=config(vein);altered["network"][0]["L"]=.2;
    Cardio1DAdapter wrong(std::make_unique<eon::cardio1d::CoupledNetwork>(altered));bad=false;
    try{wrong.restore_checkpoint(payload);}catch(const std::invalid_argument&){bad=true;}
    check(bad&&wrong.network().time()==0,"changed geometry rejected");
    auto before=a.network().volume();
    b.advance(2*h,h,{p,p});
    check(a.network().time()==2*h&&a.network().volume()==before,"clone isolation");
    auto coupled_net=std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein));
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<Cardio1DAdapter>(std::move(coupled_net)));
    models.push_back(std::make_unique<Resistor>(1e9,p+dp));
    models.push_back(std::make_unique<Resistor>(1e9,p-dp));
    Coupler c(std::move(models),{{"left",{{0,0},{1,0}},p},{"right",{{0,1},{2,0}},p}});
    Options opt;opt.abs_flow_tol=1e-14;opt.rel_flow_tol=1e-8;opt.flow_scale_m3_s=1e-7;
    opt.pressure_scale_pa=p;opt.fd_relative_step=1e-7;
    auto restarted=c.clone();
    double ledger=0;
    for(int i=0;i<10;++i) {
        auto r=c.step(h,opt);
        for(double v:r.inward_volume_m3[0])ledger+=v;
    }
    const auto& m=dynamic_cast<const Cardio1DAdapter&>(c.model(0));
    check(std::abs(m.network().volume()-v0-ledger)<1e-15,"coupled native conservation");
    const double final_residual=m.network().volume()-v0-ledger;
    std::stringstream stream;c.save_checkpoint(stream);restarted.load_checkpoint(stream);
    auto direct_step=c.step(h,opt),restart_step=restarted.step(h,opt);
    check(direct_step.pressure_pa==restart_step.pressure_pa&&direct_step.inward_volume_m3==restart_step.inward_volume_m3,
          "full coupler native 1D restart");
    check(field_equal(dynamic_cast<const Cardio1DAdapter&>(c.model(0)),
                      dynamic_cast<const Cardio1DAdapter&>(restarted.model(0))),"coupled restart physical fields");
    std::cout<<(vein?"vein":"artery")<<" native tests passed, residual "<<final_residual<<" m3\n";
}
int main()try{native(false);native(true);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
