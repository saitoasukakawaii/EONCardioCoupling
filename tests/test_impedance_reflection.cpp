#include <eoncardiocoupling/reference_models.hpp>
#ifdef EON_IMPEDANCE_NATIVE
#include "native_fixture.hpp"
#endif
#include <array>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <numeric>
#include <stdexcept>

using namespace eon::cardio::coupling;
namespace {
constexpr double base_pa=10000., amplitude_pa=80., rho=1060., radius=.003;
constexpr double length_m=.09375, young_pa=700000., thickness_m=.0003, poisson=.5;
constexpr double tau_s=1./32.;
constexpr std::size_t warm_beats=8, record_beats=2;
const double pi=std::acos(-1.), area=pi*radius*radius;
void require(bool x,const char* why){if(!x)throw std::runtime_error(why);}
double speed(){
#ifdef EON_IMPEDANCE_NATIVE
    // Linearization of the pinned arterial wall law about A=A0:
    // p-Pd=beta*(sqrt(A/A0)-1), beta=E*h/(R*(1-sigma^2)).
    return std::sqrt(young_pa*thickness_m/(radius*(1-poisson*poisson))/(2*rho));
#else
    return 4.;
#endif
}
double drive(double t,double frequency){return base_pa+amplitude_pa*std::sin(2*pi*frequency*t);}
// Stateless matched Thevenin source, with exact held right-endpoint pressure.
// Positive flow enters the SOURCE, not the artery.
class MatchedSource final:public Model{
    double z_,frequency_;
public:
    MatchedSource(double z,double frequency):z_(z),frequency_(frequency){}
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<MatchedSource>(*this);}
    Vector advance(double t,double h,const Vector& p)override{
        if(p.size()!=1||!std::isfinite(p[0])||!(h>0))
            throw std::invalid_argument("invalid impedance source step");
        return {h*(p[0]-drive(t+h,frequency_))/z_};
    }
    Matrix volume_jacobian(double,double h,const PressureWaveform& w)const override{
        if(w.kind!=Waveform::held)throw std::invalid_argument("impedance source requires held waveform");
        return {{h/z_}};
    }
};
std::unique_ptr<Model> tube(std::size_t cells){
#ifdef EON_IMPEDANCE_NATIVE
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.0, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.09375, M: 24, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    cfg["network"][0]["M"]=cells;
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(cfg);
    require(net->ports().size()==2&&net->ports()[0].node==1&&net->ports()[1].node==2,"impedance native port order");
    return std::make_unique<Cardio1DAdapter>(std::move(net));
#else
    return std::make_unique<LinearTube>(length_m,area,rho,speed(),cells,base_pa,0.,1.);
#endif
}
std::unique_ptr<Model> load(double rp,double rd,double cap){
#ifdef EON_IMPEDANCE_NATIVE
    using namespace native_fixture;
    Config c;c.rk4=false;
    // Native units mmHg, mL, s. The analytic oracle uses SI only.
    c.nodes={reservoir("port",base_pa/pa_per_mmhg),
             storage("S",base_pa/pa_per_mmhg,m3_per_ml/(cap*pa_per_mmhg)),
             reservoir("fixed",base_pa/pa_per_mmhg)};
    c.branches={edge("proximal","port","S",rp*m3_per_ml/pa_per_mmhg),
                edge("distal","S","fixed",rd*m3_per_ml/pa_per_mmhg)};
    return std::make_unique<Cardio0DAdapter>(c,std::vector<std::string>{"port"},.001);
#else
    return std::make_unique<Windkessel>(rp,cap,rd,base_pa,base_pa);
#endif
}
double tube_inventory(const Coupler& c){
#ifdef EON_IMPEDANCE_NATIVE
    return dynamic_cast<const Cardio1DAdapter&>(c.model(1)).network().volume();
#else
    return dynamic_cast<const LinearTube&>(c.model(1)).storage_change_m3();
#endif
}
std::array<double,3> load_state(const Coupler& c){
#ifdef EON_IMPEDANCE_NATIVE
    const auto& z=dynamic_cast<const Cardio0DAdapter&>(c.model(2));
    return {z.state().p.at(1)*pa_per_mmhg,z.storage_change_m3(),z.other_external_inward_m3()};
#else
    const auto& z=dynamic_cast<const Windkessel&>(c.model(2));
    return {z.pressure_pa(),z.storage_change_m3(),-z.reservoir_volume_m3()};
#endif
}
void run(std::ostream& out,unsigned frequency){
#ifdef EON_IMPEDANCE_NATIVE
    constexpr std::size_t cells=24, steps_per_second=8192;
    constexpr const char* kind="native";
#else
    constexpr std::size_t cells=48, steps_per_second=2048;
    constexpr const char* kind="linear";
#endif
    const std::size_t beat_steps=steps_per_second/frequency;
    const std::size_t total=(warm_beats+record_beats)*beat_steps;
    const double dt=1./steps_per_second,z=rho*speed()/area,rp=.6*z,rd=1.4*z,cap=tau_s/rd;
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<MatchedSource>(z,frequency));
    models.push_back(tube(cells));models.push_back(load(rp,rd,cap));
    Coupler c(std::move(models),{{"proximal",{{0,0},{1,0}},base_pa},{"distal",{{1,1},{2,0}},base_pa}});
    Options opts;opts.waveform=Waveform::held;opts.abs_flow_tol=1e-13;
    opts.rel_flow_tol=1e-9;opts.flow_scale_m3_s=amplitude_pa/z;
    for(std::size_t k=0;k<total;++k){
        const double t=c.time_s(),end=double(k+1)/steps_per_second;
        require(end-t==dt,"nonuniform impedance time grid");
        const double inventory=tube_inventory(c);
        const auto old=load_state(c);
#ifdef EON_IMPEDANCE_NATIVE
        const auto& pre=dynamic_cast<const Cardio1DAdapter&>(c.model(1));
        require(dt<.65*pre.network().maxDt(),"native impedance CFL margin");
#endif
        const auto result=c.step(dt,opts);
        require(c.time_s()==end,"impedance clock");
#ifdef EON_IMPEDANCE_NATIVE
        const auto& accepted=dynamic_cast<const Cardio1DAdapter&>(c.model(1));
        require(accepted.network().time()==end&&accepted.last_native_substeps()==1,
                "native impedance expected one actual FV step");
        dynamic_cast<const Cardio0DAdapter&>(c.model(2)).validate_checkpoint_time(end);
#endif
        const auto next=load_state(c);
        const auto& v=result.inward_volume_m3;
        out<<kind<<','<<frequency<<','<<k<<','<<t<<','<<end<<','<<cells<<','<<drive(end,frequency)
           <<','<<result.pressure_pa.at(0)<<','<<result.pressure_pa.at(1)
           <<','<<v.at(0).at(0)<<','<<v.at(1).at(0)<<','<<v.at(1).at(1)<<','<<v.at(2).at(0)
           <<','<<inventory<<','<<tube_inventory(c)<<','<<old[0]<<','<<next[0]
           <<','<<old[1]<<','<<next[1]<<','<<next[2]-old[2]<<'\n';
    }
    std::cout<<kind<<" "<<frequency<<" Hz: "<<total<<" windows, Z0="<<z<<" Pa s/m3\n";
}
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: impedance_validation evidence.csv");
    std::ofstream out(argv[1]);require(bool(out),"impedance evidence open");
    out.imbue(std::locale::classic());out<<std::setprecision(17)
       <<"kind,hz,k,t0,t1,cells,source_pa,p_in,p_out,v_source,v_tube_in,v_tube_out,v_load,tube_before,tube_after,pc_before,pc_after,load_before,load_after,external\n";
    for(unsigned f:{16u,32u})run(out,f);
    out.close();require(bool(out),"impedance evidence write");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
