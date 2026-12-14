#include "native_fixture.hpp"
#include <array>
#include <locale>
#include <sstream>

using namespace native_fixture;
namespace {
constexpr double period=.8;
constexpr std::size_t windows=2000, phases=40;
constexpr std::array<double,2> fraction{.6,.4};
Config region(std::size_t i){
    auto cfg=bed();
    // Parallel beds preserve the baseline aggregate compliance and nominal
    // conductance. The two distinct loads are not fitted to patient data.
    for(auto& node:cfg.nodes)if(node.activation!=Activation::pressure){
        node.ep/=fraction[i];node.v0*=fraction[i];node.vinit*=fraction[i];
    }
    for(auto& branch:cfg.branches)branch.r/=fraction[i];
    return cfg;
}
Coupler make_loop(){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: aorta, sn: 1, tn: 2, L: 0.06, M: 12, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: artery1, sn: 2, tn: 3, L: 0.08, M: 16, R0: 0.002324, E: 700000, h0: 0.0002324, Pd: 10000, outletType: external}
  - {label: artery2, sn: 2, tn: 4, L: 0.1, M: 20, R0: 0.001897, E: 700000, h0: 0.0001897, Pd: 10000, outletType: external}
  - {label: vein1, sn: 5, tn: 6, L: 0.08, M: 16, R0: 0.003873, E: 70000, h0: 0.0003873, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
  - {label: vein2, sn: 7, tn: 8, L: 0.1, M: 20, R0: 0.003162, E: 70000, h0: 0.0003162, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)"));
    constexpr std::array<int,7> nodes{1,3,4,5,6,7,8};
    require(net->ports().size()==nodes.size(),"closed-loop terminal count");
    for(std::size_t i=0;i<nodes.size();++i)
        require(net->ports()[i].node==nodes[i],"closed-loop terminal order");
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(heart(),std::vector<std::string>{"Ain","Vout"},.0002));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    for(std::size_t i=0;i<2;++i)
        m.push_back(std::make_unique<Cardio0DAdapter>(region(i),std::vector<std::string>{"Aout","Vin"},.0002));
    // The arterial bifurcation lives inside the native FV network. The
    // two distinct veins meet at a three-port coupling junction at the
    // heart return; no additional mass storage is assigned to that junction.
    return Coupler(std::move(m),{
        {"aorta",{{0,0},{1,0}},10000.},
        {"artery1",{{1,1},{2,0}},10000.},
        {"artery2",{{1,2},{3,0}},10000.},
        {"vein1",{{2,1},{1,3}},1000.},
        {"vein2",{{3,1},{1,5}},1000.},
        {"return",{{1,4},{1,6},{0,1}},1000.}});
}
const Cardio0DAdapter& zero(const Coupler& c,std::size_t i){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(i));
}
const Cardio1DAdapter& one(const Coupler& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(1));
}
double inventory0(const Coupler& c,std::size_t i){
    const auto& v=zero(c,i).state().v;
    return m3_per_ml*std::accumulate(v.begin(),v.end(),0.);
}
std::array<double,4> inventory(const Coupler& c){
    return {inventory0(c,0),one(c).network().volume(),inventory0(c,2),inventory0(c,3)};
}
std::string checkpoint(const Coupler& c){
    std::ostringstream s;c.save_checkpoint(s);return s.str();
}
void snapshot(std::ostream& out,const Coupler& c,std::size_t phase){
    constexpr std::array<const char*,5> labels{"aorta","artery1","artery2","vein1","vein2"};
    constexpr std::array<std::size_t,5> cells{12,16,20,16,20};
    const auto f=one(c).network().committedFields();
    require(f.size()==labels.size(),"closed-loop field vessel count");
    for(std::size_t i=0;i<f.size();++i){
        require(f[i].label==labels[i]&&f[i].area.size()==cells[i]&&f[i].flow.size()==cells[i],
                "closed-loop field layout");
        for(std::size_t j=0;j<cells[i];++j){
            require(std::isfinite(f[i].area[j])&&f[i].area[j]>0.&&std::isfinite(f[i].flow[j]),
                    "closed-loop nonphysical native field");
            out<<phase<<','<<c.time_s()<<','<<labels[i]<<','<<j<<','<<f[i].area[j]<<','<<f[i].flow[j]<<'\n';
        }
    }
}
}
int main(int argc,char** argv)try{
    if(argc!=3)throw std::invalid_argument("usage: native_multiterritory ledger.csv fields.csv");
    std::ofstream raw(argv[1]),fields(argv[2]);require(bool(raw)&&bool(fields),"closed-loop evidence open");
    raw.imbue(std::locale::classic());fields.imbue(std::locale::classic());
    raw<<std::setprecision(17)<<"k,t0,t1,rejected";
    for(auto part:{"heart","fv","bed1","bed2"})raw<<','<<part<<"_before,"<<part<<"_after";
    for(auto port:{"h_a","h_v","aorta","a1","a2","v1_in","v1_out","v2_in","v2_out","b1_a","b1_v","b2_a","b2_v"})
        raw<<','<<port;
    for(auto name:{"aorta","artery1","artery2","vein1","vein2","return"})raw<<",p_"<<name;
    raw<<",ext_heart,ext_bed1,ext_bed2,heart_lv_ml,heart_rv_ml,heart_lv_mmhg,heart_rv_mmhg\n";
    fields<<std::setprecision(17)<<"phase,time_s,vessel,cell,area_m2,flow_m3_s\n";
    auto c=make_loop();snapshot(fields,c,0);
    Options o;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;o.flow_scale_m3_s=1e-5;
    const auto init=inventory(c);
    const double initial=std::accumulate(init.begin(),init.end(),0.);
    std::array<double,4> net_region{};std::size_t accepted=0,retries=0;
    bool restarted=false;
    for(std::size_t k=0;k<windows;++k){
        const double end=period*(double(k+1)/windows);
        while(c.time_s()<end){
            require(accepted<10000,"closed-loop accepted window budget");
            const auto before=inventory(c);
            const double t=c.time_s(),h=end-t;
            const std::array<double,3> ext_before{zero(c,0).other_external_inward_m3(),
                zero(c,2).other_external_inward_m3(),zero(c,3).other_external_inward_m3()};
            std::unique_ptr<Coupler> replay;
            if(k==windows/2&&!restarted){
                replay=std::make_unique<Coupler>(make_loop());
                std::istringstream s(checkpoint(c));replay->load_checkpoint(s);
                require(checkpoint(*replay)==checkpoint(c),"multiterritory restart roundtrip");
                restarted=true;
            }
            auto r=c.step_with_retry(h,std::min(h,1e-9),o,18);
            ++accepted;retries+=r.rejected_steps;
            require(c.time_s()==r.end_s&&r.end_s<=end&&one(c).network().time()==r.end_s,
                    "multiterritory clock or phase overshoot");
            for(std::size_t i:{0u,2u,3u})zero(c,i).validate_checkpoint_time(c.time_s());
            if(replay){
                auto q=replay->step_with_retry(h,std::min(h,1e-9),o,18);
                require(q.pressure_pa==r.pressure_pa&&q.inward_volume_m3==r.inward_volume_m3&&
                        checkpoint(*replay)==checkpoint(c),"multiterritory exact restart continuation");
            }
            const auto after=inventory(c);
            const auto& v=r.inward_volume_m3;
            require(v.size()==4&&v[0].size()==2&&v[1].size()==7&&v[2].size()==2&&v[3].size()==2,
                    "multiterritory exchange shape");
            for(std::size_t i=0;i<4;++i){
                const double residual=after[i]-before[i]-std::accumulate(v[i].begin(),v[i].end(),0.);
                require(std::isfinite(residual)&&std::abs(residual)<1e-12,"multiterritory domain balance");
            }
            require(std::abs(std::accumulate(after.begin(),after.end(),0.)-initial)<1e-10,
                    "multiterritory global volume balance");
            for(double residual:r.junction_volume_residual_m3)
                require(std::isfinite(residual)&&std::abs(residual)<1e-12,"multiterritory junction balance");
            const std::array<double,3> external{zero(c,0).other_external_inward_m3()-ext_before[0],
                zero(c,2).other_external_inward_m3()-ext_before[1],zero(c,3).other_external_inward_m3()-ext_before[2]};
            for(double x:external)require(x==0.,"closed loop has an unregistered external source");
            net_region[0]+=v[2][0];net_region[1]+=v[3][0];
            net_region[2]-=v[1][4];net_region[3]-=v[1][6];
            raw<<k<<','<<t<<','<<r.end_s<<','<<r.rejected_steps;
            for(std::size_t i=0;i<4;++i)raw<<','<<before[i]<<','<<after[i];
            for(const auto& d:v)for(double value:d)raw<<','<<value;
            for(double p:r.pressure_pa)raw<<','<<p;
            for(double x:external)raw<<','<<x;
            const auto& state=zero(c,0).state();
            raw<<','<<state.v.at(1)<<','<<state.v.at(3)<<','<<state.p.at(1)<<','<<state.p.at(3)<<'\n';
        }
        if((k+1)%(windows/phases)==0)snapshot(fields,c,(k+1)/(windows/phases));
    }
    require(c.time_s()==period&&accepted>=windows&&restarted,"incomplete multiterritory beat");
    for(double x:net_region)require(std::isfinite(x)&&x>0.,"nonpositive regional net transport");
    raw.close();fields.close();require(bool(raw)&&bool(fields),"closed-loop evidence write");
    std::cout<<"native multiterritory closed loop: "<<accepted<<" accepted windows, "<<retries<<" rejected attempts, exact restart passed\n";
    return 0;
}catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
