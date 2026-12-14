#include "native_fixture.hpp"
#include <array>
#include <sstream>

using namespace native_fixture;
namespace {
constexpr double base_pa=10000., step_s=.00005;
constexpr std::size_t windows=64;
constexpr std::array<double,3> fixed_pa{10400.,9700.,9400.};
constexpr std::array<double,3> ep{.5,.7,.9}, r1{.3,.4,.5}, r2{.7,.8,.9};

Config rcr(std::size_t i){
    Config c;
    c.rk4=false;
    c.nodes={reservoir("port",base_pa/pa_per_mmhg),
             storage("S",base_pa/pa_per_mmhg,ep[i]),
             reservoir("fixed",fixed_pa[i]/pa_per_mmhg)};
    c.branches={edge("proximal","port","S",r1[i]),
                edge("distal","S","fixed",r2[i])};
    return c;
}
Coupler make_y(){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.055, M: 4, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: daughter1, sn: 2, tn: 3, L: 0.085, M: 4, R0: 0.0024, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
  - {label: daughter2, sn: 2, tn: 4, L: 0.115, M: 4, R0: 0.0021, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)"));
    require(net->ports().size()==3,"Y topology port count");
    const std::array<int,3> nodes{1,3,4};
    std::vector<std::unique_ptr<Model>> models;
    std::vector<Junction> junctions;
    for(std::size_t i=0;i<3;++i){
        require(net->ports()[i].node==nodes[i],"Y topology port order");
        models.push_back(std::make_unique<Cardio0DAdapter>(rcr(i),std::vector<std::string>{"port"},.001));
        junctions.push_back({"Y"+std::to_string(i),{{i,0},{3,i}},base_pa});
    }
    models.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    return Coupler(std::move(models),std::move(junctions));
}
const Cardio0DAdapter& zero(const Coupler& c,std::size_t i){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(i));
}
const Cardio1DAdapter& one(const Coupler& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(3));
}
std::string checkpoint(const Coupler& c){
    std::ostringstream out;c.save_checkpoint(out);return out.str();
}
void run(std::ostream& raw,Waveform mode){
    auto c=make_y();Options opts;opts.waveform=mode;
    opts.abs_flow_tol=1e-13;opts.rel_flow_tol=1e-9;opts.flow_scale_m3_s=1e-6;
    for(std::size_t k=0;k<windows;++k){
        const double t=c.time_s(),end=step_s*double(k+1);
        const double v1before=one(c).network().volume();
        const auto pbefore=c.pressure_pa();
        std::array<double,3> ps{},vs{},ext{};
        for(std::size_t i=0;i<3;++i){
            ps[i]=zero(c,i).state().p.at(1);
            vs[i]=zero(c,i).storage_change_m3();
            ext[i]=zero(c,i).other_external_inward_m3();
        }
        // Exactly one native FV substep is required by the independent
        // pressure-work oracle. This fixture does not qualify multirate work.
        require(end-t < .4*one(c).network().maxDt(),"Y qualification CFL");
        std::unique_ptr<Coupler> restored;
        if(k==windows/2){
            restored=std::make_unique<Coupler>(make_y());
            std::istringstream in(checkpoint(c));restored->load_checkpoint(in);
            require(checkpoint(*restored)==checkpoint(c),"Y restart roundtrip");
        }
        const auto result=c.step(end-t,opts);
        require(c.time_s()==end&&one(c).network().time()==end,"Y synchronized time");
        require(one(c).last_native_substeps()==1,"Y expected one native step");
        if(restored){
            const auto repeat=restored->step(end-t,opts);
            require(repeat.pressure_pa==result.pressure_pa&&
                    repeat.inward_volume_m3==result.inward_volume_m3&&
                    checkpoint(*restored)==checkpoint(c),"Y exact restart continuation");
        }
        raw<<(mode==Waveform::held?"held":"linear")<<','<<k<<','<<t<<','<<end
           <<','<<v1before<<','<<one(c).network().volume();
        for(std::size_t i=0;i<3;++i){
            const auto& z=zero(c,i);
            raw<<','<<pbefore.at(i)<<','<<result.pressure_pa.at(i)
               <<','<<ps[i]<<','<<z.state().p.at(1)
               <<','<<vs[i]<<','<<z.storage_change_m3()
               <<','<<z.other_external_inward_m3()-ext[i]
               <<','<<result.inward_volume_m3.at(i).at(0)
               <<','<<result.inward_volume_m3.at(3).at(i)
               <<','<<one(c).last_inward_pressure_work_j().at(i);
        }
        raw<<'\n';
    }
}
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: test_native_y_rcr evidence.csv");
    std::ofstream out(argv[1]);require(bool(out),"Y evidence open");
    out<<std::setprecision(17)<<"mode,k,t0,t1,v1_before,v1_after";
    for(std::size_t i=0;i<3;++i)
        for(auto name:{"p0","p1","s0","s1","v0","v1","external","q0d","q1d","work"})
            out<<','<<name<<'_'<<i;
    out<<'\n';
    run(out,Waveform::held);run(out,Waveform::linear);
    out.close();require(bool(out),"Y evidence write");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
