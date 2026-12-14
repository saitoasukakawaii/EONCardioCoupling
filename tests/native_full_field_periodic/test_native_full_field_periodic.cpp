#include "../native_fixture.hpp"
#include <eoncardiocoupling/full_field_periodic.hpp>
#include <filesystem>
#include <locale>
#include <sstream>

using namespace native_fixture;
namespace {
namespace fs=std::filesystem;
constexpr double period=.8,macro_h=.0005,zero_h=.001;
constexpr std::size_t phases=40,full_budget=20,prep_budget=100,cells=4;
const Cardio0DAdapter& zero(const auto& c,std::size_t i){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(i));
}
const Cardio1DAdapter& one(const auto& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(1));
}
std::vector<Junction> joints(const Vector& p){
    require(p.size()==4,"periodic junction shape");
    return {{"aorta",{{0,0},{1,0}},p[0]},
        {"distal_artery",{{1,1},{2,0}},p[1]},
        {"proximal_vein",{{2,1},{1,2}},p[2]},
        {"venous_return",{{1,3},{0,1}},p[3]}};
}
Coupler make_reduced(){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 4, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 4, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)");
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(cfg);
    require(net->ports().size()==4,"periodic port count");
    for(std::size_t j=0;j<4;++j){
        const auto& p=net->ports()[j];
        require(p.node==j+1&&p.vessel==(j<2?"artery":"vein")&&
            p.end==(j%2==0?eon::cardio1d::End::inlet:eon::cardio1d::End::outlet),"periodic port mapping");
    }
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(heart(),std::vector<std::string>{"Ain","Vout"},zero_h));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    m.push_back(std::make_unique<Cardio0DAdapter>(bed(),std::vector<std::string>{"Aout","Vin"},zero_h));
    return Coupler(std::move(m),joints({10000.,10000.,1000.,1000.}));
}
FullFieldCoupler make_full(const Coupler& c){
    std::vector<std::unique_ptr<Model>> m;
    for(std::size_t i=0;i<3;++i)m.push_back(c.model(i).clone());
    return FullFieldCoupler(std::move(m),joints(c.pressure_pa()),c.time_s());
}
struct Physical{Vector values,abs;std::vector<std::string> names;};
Physical physical(const auto& c){
    Physical z;
    auto put=[&](const std::string& prefix,const Vector& x,std::size_t n,double tol){
        require(x.size()==n,"periodic state shape");
        for(std::size_t j=0;j<n;++j){
            require(std::isfinite(x[j]),"nonfinite periodic state");
            z.names.push_back(prefix+std::to_string(j));z.values.push_back(x[j]);z.abs.push_back(tol);
        }
    };
    auto scalar=[&](const std::string& name,double x,double tol){
        require(std::isfinite(x),"nonfinite periodic scalar");
        z.names.push_back(name);z.values.push_back(x);z.abs.push_back(tol);
    };
    for(std::size_t k:{0u,2u}){
        const auto& s=zero(c,k).state();const auto p=k==0?"h_":"b_";
        const auto n=k==0?8u:4u,m=k==0?7u:3u;
        require(s.motion.empty()&&s.ppc.empty(),"fixture must not omit dynamic valve/pericardial state");
        put(std::string(p)+"p_",s.p,n,.01);put(std::string(p)+"v_",s.v,n,.005);
        put(std::string(p)+"q_",s.q,m,.01);
    }
    const auto fields=one(c).network().committedFields();
    require(fields.size()==2,"periodic native vessel count");
    for(std::size_t j=0;j<2;++j){
        const auto& f=fields[j];
        require(f.label==(j==0?"artery":"vein")&&f.previousArea.empty(),"fixture must not omit viscoelastic history");
        put(f.label+"_a_",f.area,cells,1e-9);put(f.label+"_q_",f.flow,cells,1e-9);
    }
    scalar("native_volume",one(c).network().volume(),1e-9);
    scalar("heart_external",zero(c,0).other_external_inward_m3(),1e-15);
    scalar("bed_external",zero(c,2).other_external_inward_m3(),1e-15);
    for(std::size_t k=0;k<3;++k)c.model(k).validate_checkpoint_time(c.time_s());
    return z;
}
double inventory(const auto& c){
    const auto& h=zero(c,0).state().v;const auto& b=zero(c,2).state().v;
    return m3_per_ml*(std::accumulate(h.begin(),h.end(),0.)+std::accumulate(b.begin(),b.end(),0.))+
        one(c).network().volume();
}
PeriodicOptions controls(const Physical& z){
    PeriodicOptions p;p.period_s=period;p.phases=phases;p.max_step_s=macro_h;
    p.max_cycles=full_budget;p.consecutive=2;p.pressure_abs_pa=1.;p.flow_abs_m3_s=1e-9;
    p.relative=1e-3;p.state_abs=z.abs;return p;
}
std::string checkpoint(const FullFieldCoupler& c){
    std::ostringstream out;c.save_checkpoint(out);return out.str();
}
void save(const fs::path& path,const std::string& bytes){
    std::ofstream out(path,std::ios::binary);require(bool(out),"checkpoint evidence open");
    out.write(bytes.data(),static_cast<std::streamsize>(bytes.size()));
    out.close();require(bool(out),"checkpoint evidence write");
}
class History{
    std::ofstream out_;double origin_;std::size_t width_;
    void row(std::size_t beat,std::size_t phase,double a,double b,const Vector& data){
        require(data.size()==width_,"periodic evidence row shape");
        out_<<beat<<','<<phase<<','<<a<<','<<b;
        for(double x:data){require(std::isfinite(x),"nonfinite periodic evidence");out_<<','<<x;}
        out_<<'\n';
    }
public:
    History(const fs::path& path,const FullFieldCoupler& c,const Physical& z):
        out_(path),origin_(c.time_s()),width_(12+z.names.size()){
        require(bool(out_),"periodic history open");out_.imbue(std::locale::classic());out_<<std::setprecision(17);
        out_<<"beat,phase,t0,t1,p_aorta,p_distal_artery,p_proximal_vein,p_venous_return"
            <<",q_h_Ain,q_h_Vout,q_artery_in,q_artery_out,q_vein_in,q_vein_out,q_b_Aout,q_b_Vin";
        for(const auto& name:z.names)out_<<','<<name;out_<<'\n';
        Vector first=c.pressure_pa();first.insert(first.end(),8,0.);
        first.insert(first.end(),z.values.begin(),z.values.end());row(0,0,origin_,origin_,first);
        out_.flush();require(bool(out_),"initial history write");
    }
    void append(const PeriodicReport& r){
        require(r.last_cycle.size()==phases&&r.phase_s.size()==phases,"periodic phase coverage");
        for(std::size_t j=0;j<phases;++j){
            const double a=(r.cycles==1&&j==0)?origin_:
                origin_+period*(double(r.cycles-1)+double(j)/phases);
            const double b=origin_+period*(double(r.cycles-1)+double(j+1)/phases);
            require(b>a&&r.phase_s[j]==period*(double(j+1)/phases),"periodic phase grid");
            row(r.cycles,j+1,a,b,r.last_cycle[j]);
        }
        out_.flush();require(bool(out_),"complete history write");
    }
    void close(){out_.close();require(bool(out_),"history close");}
};
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: test_native_full_field_periodic evidence-directory");
    const fs::path dir(argv[1]);fs::create_directories(dir);
    auto reduced=make_reduced();const auto initial=physical(reduced);const double original_inventory=inventory(reduced);
    auto p=controls(initial),prep=p;prep.max_cycles=prep_budget;
    Options ro;ro.waveform=Waveform::held;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    // Preparation is explicitly reduced, on the same new coarse fixture.
    // It is NOT counted toward full-field periodic acceptance.
    const auto preparation=run_periodic(reduced,prep,[](const Coupler& c){return physical(c).values;},ro);
    std::cout<<std::setprecision(17)<<"reduced preparation cycles="<<preparation.cycles
        <<" converged="<<preparation.converged<<" worst="<<preparation.worst_scaled_error<<std::endl;
    require(preparation.converged&&std::abs(inventory(reduced)-original_inventory)<1e-9,"reduced preparation failed");
    auto full=make_full(reduced);
    const auto z=physical(full);require(z.names==initial.names&&z.abs==initial.abs,"prepared observer identity");
    const double origin=full.time_s();
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;
    fo.rel_flow_tol=ro.rel_flow_tol;fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;
    fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    const auto observe=[](const FullFieldCoupler& c){return physical(c).values;};
    const auto cap=[](const FullFieldCoupler& c){return .4*one(c).network().maxDt();};
    History history(dir/"history.csv",full,z);
    const auto r=run_full_field_periodic(full,p,observe,fo,cap,[&](const PeriodicReport& beat){
        history.append(beat);
        std::cout<<"full-field cycles="<<beat.cycles<<" worst="<<beat.worst_scaled_error
            <<" streak="<<beat.stable_cycles<<" accepted="<<beat.accepted_steps<<" retries="<<beat.rejected_steps<<std::endl;
    });
    history.close();
    require(r.converged&&r.cycles>=3&&r.stable_cycles>=2,"full-field periodic budget exhausted");
    require(std::abs(inventory(full)-original_inventory)<1e-9,"full-field inventory drift");
    const auto saved=checkpoint(full);save(dir/"converged.chk",saved);
    // Construct fresh independent native instances; do not clone the converged
    // full-field state as the source of the restoration test.
    auto fresh=make_reduced();auto restored=make_full(fresh);
    std::istringstream in(saved);restored.load_checkpoint(in);
    const auto roundtrip=checkpoint(restored);save(dir/"restored.chk",roundtrip);
    require(saved==roundtrip&&observe(full)==observe(restored),"periodic checkpoint roundtrip");
    auto next=p;next.max_cycles=1;
    History direct_csv(dir/"direct.csv",full,physical(full));
    History replay_csv(dir/"replay.csv",restored,physical(restored));
    const auto direct=run_full_field_periodic(full,next,observe,fo,cap,[&](const PeriodicReport& b){direct_csv.append(b);});
    const auto replay=run_full_field_periodic(restored,next,observe,fo,cap,[&](const PeriodicReport& b){replay_csv.append(b);});
    direct_csv.close();replay_csv.close();
    const auto d=checkpoint(full),e=checkpoint(restored);
    save(dir/"direct.chk",d);save(dir/"replay.chk",e);
    require(d==e&&direct.last_cycle==replay.last_cycle&&direct.accepted_steps==replay.accepted_steps&&
        direct.rejected_steps==replay.rejected_steps&&observe(full)==observe(restored),"exact next full-field beat replay");
    require(std::abs(inventory(full)-original_inventory)<1e-9,"restarted full-field inventory");
    std::ofstream meta(dir/"metadata.json");require(bool(meta),"periodic metadata open");
    meta.imbue(std::locale::classic());meta<<std::setprecision(17)
        <<"{\n  \"schema\": 1,\n  \"origin_s\": "<<origin<<",\n  \"prep_cycles\": "<<preparation.cycles
        <<",\n  \"prep_worst_scaled_error\": "<<preparation.worst_scaled_error
        <<",\n  \"cycles\": "<<r.cycles<<",\n  \"stable_cycles\": "<<r.stable_cycles
        <<",\n  \"reported_error\": "<<r.worst_scaled_error
        <<",\n  \"accepted_steps\": "<<r.accepted_steps<<",\n  \"rejected_steps\": "<<r.rejected_steps
        <<",\n  \"direct_steps\": "<<direct.accepted_steps<<",\n  \"replay_steps\": "<<replay.accepted_steps
        <<",\n  \"original_inventory_m3\": "<<original_inventory
        <<",\n  \"exact_next_beat_replay\": true\n}\n";
    meta.close();require(bool(meta),"periodic metadata write");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
