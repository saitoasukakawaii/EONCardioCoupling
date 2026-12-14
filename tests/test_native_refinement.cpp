#include "native_fixture.hpp"
#include <array>
#include <locale>

using namespace native_fixture;
namespace {
constexpr double base=10000., length=.1, horizon=1./64.;
constexpr std::size_t phases=16;
constexpr std::array<double,2> fixed{10400.,9600.};
constexpr std::array<double,2> elastance{5.,4.}, r1{.4,.5}, r2{.6,.7};
struct Level{const char* id;std::size_t cells,steps;};
// The finest time case is also the second spatial level. Every spatial
// level has the identical macro step and exactly one native FV update.
constexpr std::array<Level,7> levels{{
    {"t0",16,128},{"t1",16,256},{"t2",16,512},{"t3",16,1024},
    {"s0",8,1024},{"s2",32,1024},{"s3",64,1024}
}};
Config circuit(std::size_t i){
    Config c;c.rk4=false;
    c.nodes={reservoir("port",base/pa_per_mmhg),
             storage("S",base/pa_per_mmhg,elastance[i]),
             reservoir("fixed",fixed[i]/pa_per_mmhg)};
    c.branches={edge("proximal","port","S",r1[i]),edge("distal","S","fixed",r2[i])};
    return c;
}
Coupler make_model(std::size_t cells){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 16, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    cfg["network"][0]["M"]=cells;
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(cfg);
    require(net->ports().size()==2&&net->ports()[0].node==1&&net->ports()[1].node==2,"refinement port order");
    std::vector<std::unique_ptr<Model>> models;
    for(std::size_t i=0;i<2;++i)
        models.push_back(std::make_unique<Cardio0DAdapter>(circuit(i),std::vector<std::string>{"port"},.001));
    models.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    return Coupler(std::move(models),{{"in",{{0,0},{2,0}},base},{"out",{{1,0},{2,1}},base}});
}
const Cardio0DAdapter& zero(const Coupler& c,std::size_t i){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(i));
}
const Cardio1DAdapter& one(const Coupler& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(2));
}
void sample(std::ostream& fields,const Level& level,const Coupler& c,std::size_t phase){
    const auto f=one(c).network().committedFields();
    require(f.size()==1&&f[0].area.size()==level.cells&&f[0].flow.size()==level.cells,"refinement field shape");
    for(std::size_t i=0;i<level.cells;++i){
        require(std::isfinite(f[0].area[i])&&f[0].area[i]>0.&&std::isfinite(f[0].flow[i]),"invalid accepted FV cell");
        fields<<level.id<<','<<phase<<','<<c.time_s()<<','<<i<<','<<f[0].area[i]<<','<<f[0].flow[i]<<'\n';
    }
}
void run(std::ostream& ledger,std::ostream& fields,const Level& level){
    auto c=make_model(level.cells);
    Options opts;opts.waveform=Waveform::held;
    opts.abs_flow_tol=1e-13;opts.rel_flow_tol=1e-9;opts.flow_scale_m3_s=1e-6;
    const double dt=horizon/double(level.steps);
    sample(fields,level,c,0);
    for(std::size_t k=0;k<level.steps;++k){
        const double t=c.time_s(),end=horizon*(double(k+1)/double(level.steps));
        require(end-t==dt,"nonuniform refinement macro grid");
        const double maxdt=one(c).network().maxDt(),vold=one(c).network().volume();
        require(dt<.65*maxdt,"refinement violates one-substep CFL margin");
        const auto pold=c.pressure_pa();
        std::array<double,2> sold{},old_storage{},old_external{};
        for(std::size_t i=0;i<2;++i){
            sold[i]=zero(c,i).state().p.at(1);
            old_storage[i]=zero(c,i).storage_change_m3();
            old_external[i]=zero(c,i).other_external_inward_m3();
        }
        // No retries, adaptive changes, or hidden CFL subcycling allowed:
        // spatial refinement must not accidentally change temporal resolution.
        const auto report=c.step(end-t,opts);
        require(c.time_s()==end&&one(c).network().time()==end&&one(c).last_native_substeps()==1,
                "refinement changed accepted grid");
        const double vnew=one(c).network().volume();
        require(std::isfinite(vold)&&std::isfinite(vnew)&&vold>0.&&vnew>0.,"refinement invalid inventory");
        ledger<<level.id<<','<<k<<','<<t<<','<<end<<','<<level.cells<<','<<maxdt<<','<<vold<<','<<vnew;
        for(std::size_t i=0;i<2;++i){
            const auto& z=zero(c,i);
            z.validate_checkpoint_time(end);
            ledger<<','<<pold.at(i)<<','<<report.pressure_pa.at(i)
                  <<','<<sold[i]<<','<<z.state().p.at(1)
                  <<','<<old_storage[i]<<','<<z.storage_change_m3()
                  <<','<<z.other_external_inward_m3()-old_external[i]
                  <<','<<report.inward_volume_m3.at(i).at(0)
                  <<','<<report.inward_volume_m3.at(2).at(i)
                  <<','<<one(c).last_inward_pressure_work_j().at(i);
        }
        ledger<<'\n';
        if((k+1)%(level.steps/phases)==0)
            sample(fields,level,c,(k+1)/(level.steps/phases));
    }
    require(c.time_s()==horizon,"incomplete refinement horizon");
    std::cout<<"native refinement "<<level.id<<": "<<level.cells<<" cells, "<<level.steps<<" accepted windows\n";
}
}
int main(int argc,char** argv)try{
    if(argc!=3)throw std::invalid_argument("usage: test_native_refinement ledger.csv fields.csv");
    std::ofstream ledger(argv[1]),fields(argv[2]);
    require(bool(ledger)&&bool(fields),"refinement evidence open");
    ledger.imbue(std::locale::classic());fields.imbue(std::locale::classic());
    ledger<<std::setprecision(17)<<"case,k,t0,t1,cells,max_dt1,v1_before,v1_after";
    for(std::size_t i=0;i<2;++i)
        for(auto name:{"p0","p1","s0","s1","v0","v1","external","q0d","q1d","work"})
            ledger<<','<<name<<'_'<<i;
    ledger<<'\n';
    fields<<std::setprecision(17)<<"case,phase,time_s,cell,area_m2,flow_m3_s\n";
    for(const auto& level:levels)run(ledger,fields,level);
    ledger.close();fields.close();require(bool(ledger)&&bool(fields),"refinement evidence write");
    return 0;
}catch(const std::exception& ex){std::cerr<<ex.what()<<'\n';return 1;}
