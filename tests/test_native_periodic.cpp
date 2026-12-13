#include "native_fixture.hpp"
#include <eoncardiocoupling/periodic.hpp>
#include <sstream>
#include <fstream>
#include <iomanip>
using namespace eon::cardio::coupling;
using namespace native_fixture;
namespace {
struct PhysicalState {Vector values,abs;std::vector<std::string> names;};
PhysicalState physical(const Coupler& c){
    PhysicalState z;
    auto put=[&](const std::string& prefix,const Vector& v,double tol){
        for(std::size_t k=0;k<v.size();++k){
            z.values.push_back(v[k]);z.abs.push_back(tol);
            z.names.push_back(prefix+std::to_string(k));
        }
    };
    for(std::size_t i:{0u,2u}){
        const auto& s=dynamic_cast<const Cardio0DAdapter&>(c.model(i)).state();
        const auto prefix="d"+std::to_string(i)+"_";
        // Units are native mmHg, mL and mL/s; include all dynamic and
        // algebraic fields except interval-specific qmean/qforward.
        put(prefix+"p_",s.p,0.01);
        put(prefix+"v_",s.v,0.005);
        put(prefix+"q_",s.q,0.01);
        put(prefix+"motion_",s.motion,1e-6);
        put(prefix+"ppc_",s.ppc,0.01);
    }
    const auto& one=dynamic_cast<const Cardio1DAdapter&>(c.model(1));
    for(const auto& v:one.network().committedFields()){
        put("v_"+v.label+"_area_",v.area,1e-9);
        put("v_"+v.label+"_flow_",v.flow,1e-9);
        put("v_"+v.label+"_history_",v.previousArea,1e-9);
    }
    return z;
}
double inventory(const Coupler& c){
    const auto& a=dynamic_cast<const Cardio0DAdapter&>(c.model(0));
    const auto& b=dynamic_cast<const Cardio0DAdapter&>(c.model(2));
    return m3_per_ml*(std::accumulate(a.state().v.begin(),a.state().v.end(),0.)+
                      std::accumulate(b.state().v.begin(),b.state().v.end(),0.))+
           dynamic_cast<const Cardio1DAdapter&>(c.model(1)).network().volume();
}
void write_csv(const char* path,const PeriodicReport& r,const std::vector<std::string>& names){
    std::ofstream f(path);if(!f)throw std::runtime_error("Cannot write native periodic evidence");
    f<<std::setprecision(17)<<"phase_s";
    for(auto n:{"aorta","distal_artery","proximal_vein","venous_return"})f<<",p_"<<n;
    for(auto n:{"h_Ain","h_Vout","artery_in","artery_out","vein_in","vein_out","b_Aout","b_Vin"})f<<",q_"<<n;
    for(const auto& name:names)f<<','<<name;
    f<<'\n';
    for(std::size_t j=0;j<r.last_cycle.size();++j){
        f<<r.phase_s[j];for(double v:r.last_cycle[j])f<<','<<v;f<<'\n';
    }
    f.close();if(!f)throw std::runtime_error("Failed writing native periodic evidence");
}
}
int main(int argc,char** argv)try{
    if(argc!=4)throw std::invalid_argument("usage: native_periodic previous.csv last.csv report.json");
    auto c=make_coupler();const auto initial=physical(c);const double v0=inventory(c);
    const auto observe=[](const Coupler& x){return physical(x).values;};
    PeriodicOptions p;p.period_s=.8;p.phases=40;p.max_step_s=.001;
    p.max_cycles=100;p.consecutive=2;p.pressure_abs_pa=1.;p.flow_abs_m3_s=1e-9;
    p.relative=1e-3;p.state_abs=initial.abs;
    Options o;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;o.flow_scale_m3_s=1e-5;
    // Run and compare only complete beats, with the full native physical state
    // and explicit tolerances. A nonconverged orbit is not accepted.
    auto report=run_periodic(c,p,observe,o);
    const double drift=std::abs(inventory(c)-v0);
    std::cout<<std::setprecision(17)<<"native periodic initial: cycles="<<report.cycles
             <<" converged="<<report.converged<<" error="<<report.worst_scaled_error
             <<" drift_m3="<<drift<<" worst_phase="<<report.worst_phase
             <<" worst_channel="<<report.worst_channel<<'\n';
    require(drift<1e-9,"multi-cycle inventory drift");
    require(report.converged,"native periodic orbit did not converge within cycle budget");
    const auto prev=report;
    // Compare the converged beat against an independently restored native
    // state. Check actual field and flux replay, not only time and pressure.
    std::stringstream checkpoint;c.save_checkpoint(checkpoint);
    auto restarted=make_coupler();restarted.load_checkpoint(checkpoint);
    require(physical(c).values==physical(restarted).values,"full-system restored physical state");
    auto p1=p;p1.max_cycles=1;
    auto direct=run_periodic(c,p1,observe,o),replay=run_periodic(restarted,p1,observe,o);
    require(direct.last_cycle==replay.last_cycle&&physical(c).values==physical(restarted).values,
            "full-system next-beat checkpoint replay");
    // Independent comparison is done by the Python audit on both CSVs.
    write_csv(argv[1],prev,initial.names);write_csv(argv[2],direct,initial.names);
    std::ofstream f(argv[3]);if(!f)throw std::runtime_error("Cannot write periodic metadata");
    f<<std::setprecision(17)<<"{\n  \"cycles\": "<<report.cycles
     <<",\n  \"stable_cycles\": "<<report.stable_cycles
     <<",\n  \"reported_error\": "<<report.worst_scaled_error
     <<",\n  \"relative\": "<<p.relative
     <<",\n  \"pressure_abs_pa\": "<<p.pressure_abs_pa
     <<",\n  \"flow_abs_m3_s\": "<<p.flow_abs_m3_s
     <<",\n  \"inventory_drift_m3\": "<<drift
     <<",\n  \"next_beat_exact_replay\": true,\n  \"state_tolerances\": [";
    for(std::size_t k=0;k<initial.abs.size();++k){if(k)f<<", ";f<<initial.abs[k];}
    f<<"]\n}\n";f.close();require(bool(f),"periodic metadata write failure");
    std::cout<<"native periodic next-beat exact restart replay passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
