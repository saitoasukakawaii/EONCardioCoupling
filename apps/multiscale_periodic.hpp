#pragma once
// Periodic manifest mode, built on the existing transactional native solver.
// Retain the two most recent complete beats and the complete channel mapping.
#include <eoncardiocoupling/periodic.hpp>
#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <eoncardiocoupling/storage_port.hpp>
#include <yaml-cpp/yaml.h>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <locale>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace eon::cardio::coupling {
namespace multiscale_detail {
struct Channels {
    Vector values,abs;
    std::vector<std::string> names,kinds,junctions;
    void push(std::string n,std::string k,double v,double tol,std::string j={}){
        if(!std::isfinite(v)||!std::isfinite(tol)||tol<=0)throw TrialFailure("Invalid periodic channel");
        if(n.find_first_of(",\r\n")!=std::string::npos||j.find_first_of(",\r\n")!=std::string::npos)
            throw std::invalid_argument("Invalid channel name");
        names.push_back(std::move(n));kinds.push_back(std::move(k));junctions.push_back(std::move(j));values.push_back(v);abs.push_back(tol);
    }
};
struct Tolerances {double pressure,flow,volume,area;};
inline Channels observe(const Coupler& c,std::size_t domains,const Tolerances& a){
    Channels z;
    auto put=[&](const std::string& prefix,const std::string& kind,const Vector& v,double factor,double tol){
        for(std::size_t k=0;k<v.size();++k)z.push(prefix+std::to_string(k),kind,v[k]*factor,tol);
    };
    for(std::size_t i=0;i<domains;++i){
        const auto prefix="d"+std::to_string(i)+"_";
        if(auto* zero=dynamic_cast<const Cardio0DAdapter*>(&c.model(i))){
            const auto& s=zero->state();
            // Current mixed graph supports simple storage, ideal valves and
            // inertial branches. Do not silently certify unknown mechanics.
            if(!s.motion.empty()||!s.ppc.empty())throw std::invalid_argument("Periodic observer does not cover cardiac mechanics");
            put(prefix+"p_","pressure_pa",s.p,pa_per_mmhg,a.pressure);
            put(prefix+"v_","volume_m3",s.v,m3_per_ml,a.volume);
            put(prefix+"q_","flow_m3_s",s.q,m3_per_ml,a.flow);
        }else if(auto* storage=dynamic_cast<const PressureStorage*>(&c.model(i))){
            z.push(prefix+"p_0","pressure_pa",storage->pressure_pa(),a.pressure);
            z.push(prefix+"v_0","volume_m3",storage->volume_m3(),a.volume);
        }else{
            const auto& net=dynamic_cast<const Cardio1DAdapter&>(c.model(i)).network();
            for(const auto& v:net.committedFields()){
                const auto vp=prefix+v.label+"_";
                put(vp+"a_","area_m2",v.area,1.,a.area);
                put(vp+"q_","flow_m3_s",v.flow,1.,a.flow);
                put(vp+"p_","pressure_pa",v.staticPressurePa,1.,a.pressure);
                put(vp+"prev_a_","area_m2",v.previousArea,1.,a.area);
            }
        }
    }
    return z;
}
inline std::pair<double,double> inventory(const Coupler& c,std::size_t domains){
    double volume=0.,other=0.;
    for(std::size_t i=0;i<domains;++i){
        if(auto* zero=dynamic_cast<const Cardio0DAdapter*>(&c.model(i))){
            volume+=zero->storage_change_m3();other+=zero->other_external_inward_m3();
        }else if(auto* storage=dynamic_cast<const PressureStorage*>(&c.model(i)))volume+=storage->storage_change_m3();
        else volume+=dynamic_cast<const Cardio1DAdapter&>(c.model(i)).network().volume();
    }return {volume,other};
}
inline void write_cycle(const std::filesystem::path& path,const Matrix& rows,const Vector& phase,const Channels& channels){
    if(rows.size()!=phase.size())throw std::logic_error("Periodic phase shape");
    std::ofstream f(path);f<<std::setprecision(17)<<"phase_s";
    for(const auto& n:channels.names)f<<','<<n;
    f<<'\n';
    for(std::size_t k=0;k<rows.size();++k){
        if(rows[k].size()!=channels.names.size())throw std::logic_error("Periodic channel shape");
        f<<phase[k];for(double v:rows[k])f<<','<<v;
        f<<'\n';
    }
    f.close();if(!f)throw std::runtime_error("Cannot write periodic beat");
}
} // namespace multiscale_detail

inline void run_multiscale_periodic(Coupler& c,const std::vector<Junction>& junctions,
    const YAML::Node& ds,const YAML::Node& s,const std::filesystem::path& out,
    const std::vector<eon::cardio::Config>& zero_configs,const std::vector<std::size_t>& config_index,const Options& o){
    using namespace multiscale_detail;
    const auto cfg=s["periodic"];
    Tolerances a{cfg["pressure_abs_pa"].as<double>(),cfg["flow_abs_m3_s"].as<double>(),
                 cfg["volume_abs_m3"].as<double>(),cfg["area_abs_m2"].as<double>()};
    PeriodicOptions p;p.period_s=60./s["hr"].as<double>();
    p.max_step_s=s["macro_dt_s"].as<double>();p.min_step_s=std::min(p.max_step_s,1e-9);
    p.phases=cfg["phases"].as<std::size_t>();p.max_cycles=cfg["max_cycles"].as<std::size_t>();
    p.consecutive=cfg["consecutive"].as<std::size_t>();p.relative=cfg["relative"].as<double>();
    p.pressure_abs_pa=a.pressure;p.flow_abs_m3_s=a.flow;
    if(p.phases<2||p.phases>512||p.max_cycles==0||p.max_cycles>200||p.consecutive==0||p.consecutive>20||
        !std::isfinite(p.period_s)||p.period_s<=0||!std::isfinite(p.max_step_s)||p.max_step_s<=0||
        p.phases*p.max_cycles*std::ceil(p.period_s/p.phases/p.max_step_s)>200000)
        throw std::invalid_argument("Periodic run budget");
    const auto physical=observe(c,ds.size(),a);p.state_abs=physical.abs;
    Channels channels;
    std::map<std::pair<std::size_t,std::size_t>,std::string> port_junction;
    for(const auto& j:junctions){
        channels.push("p_"+j.name,"interface_pressure_pa",0.,a.pressure,j.name);
        for(const auto& port:j.ports)
            if(!port_junction.emplace(std::make_pair(port.model,port.port),j.name).second)
                throw std::logic_error("Duplicate periodic port");
    }
    for(std::size_t i=0;i<ds.size();++i)
        for(std::size_t k=0;k<c.model(i).port_count();++k)
            channels.push("q_d"+std::to_string(i)+"_p"+std::to_string(k),"interface_inward_flow_m3_s",0.,a.flow,port_junction.at({i,k}));
    for(std::size_t k=0;k<physical.values.size();++k)
        channels.push(physical.names[k],physical.kinds[k],physical.values[k],physical.abs[k]);
    if(channels.names.size()*p.phases>2000000)throw std::invalid_argument("Periodic channel budget");
    // Labels are derived from the exact parsed native Config and the actual
    // committed mesh order, never guessed from the input module order.
    struct Label {std::string domain,object,cell,x;};
    std::map<std::string,Label> labels;
    auto label=[&](const std::string& key,std::string domain,std::string object,std::string cell={},std::string x={}){
        for(const auto* value:{&domain,&object,&cell,&x})
            if(value->find_first_of(",\r\n")!=std::string::npos)throw std::invalid_argument("Invalid periodic label");
        if(!labels.emplace(key,Label{std::move(domain),std::move(object),std::move(cell),std::move(x)}).second)
            throw std::logic_error("Duplicate periodic label");
    };
    for(const auto& j:junctions){
        label("p_"+j.name,"",j.name);
        for(const auto& port:j.ports)label("q_d"+std::to_string(port.model)+"_p"+std::to_string(port.port),
            std::to_string(port.model),j.name+" / port "+std::to_string(port.port));
    }
    for(std::size_t i=0;i<ds.size();++i){
        const auto d=std::to_string(i),prefix="d"+d+"_";
        if(dynamic_cast<const Cardio0DAdapter*>(&c.model(i))){
            const auto& cfg=zero_configs.at(config_index.at(i));
            for(std::size_t k=0;k<cfg.nodes.size();++k){
                label(prefix+"p_"+std::to_string(k),d,cfg.nodes[k].name);
                label(prefix+"v_"+std::to_string(k),d,cfg.nodes[k].name);
            }
            for(std::size_t k=0;k<cfg.branches.size();++k)
                label(prefix+"q_"+std::to_string(k),d,cfg.branches[k].name);
        }else if(dynamic_cast<const PressureStorage*>(&c.model(i))){
            const auto name=ds[i]["config"]["name"].as<std::string>();
            label(prefix+"p_0",d,name);label(prefix+"v_0",d,name);
        }else{
            const auto& net=dynamic_cast<const Cardio1DAdapter&>(c.model(i)).network();
            for(const auto& v:net.committedFields()){
                const auto vp=prefix+v.label+"_";
                auto cells=[&](const std::string& field,const Vector& values){
                    for(std::size_t k=0;k<values.size();++k){
                        std::ostringstream x;x<<std::setprecision(17)<<v.positionM.at(k);
                        label(vp+field+std::to_string(k),d,v.label,std::to_string(k),x.str());
                    }
                };
                cells("a_",v.area);cells("q_",v.flow);cells("p_",v.staticPressurePa);cells("prev_a_",v.previousArea);
            }
        }
    }
    if(labels.size()!=channels.names.size())throw std::logic_error("Periodic label count mismatch");
    std::ofstream mapping(out/"periodic_labels.csv");
    mapping<<"channel,domain,object,cell,x_m\n";
    for(const auto& n:channels.names){
        const auto& l=labels.at(n);mapping<<n<<','<<l.domain<<','<<l.object<<','<<l.cell<<','<<l.x<<'\n';
    }
    mapping.close();if(!mapping)throw std::runtime_error("Cannot write periodic labels");
    std::ofstream history(out/"periodic_history.csv");
    history<<std::setprecision(17)<<"cycle,stable_cycles,worst_scaled_error,worst_phase,worst_channel,accepted_steps,rejected_steps,inventory_change_m3,external_inward_m3,global_budget_m3\n";
    std::ofstream grid(out/"periodic_windows.csv");
    grid.imbue(std::locale::classic());
    grid<<std::setprecision(17)<<"beat,phase,nominal_window,t0_s,t1_s,rejected_steps,domain,dimension,native_substeps\n";
    if(!grid)throw std::runtime_error("Cannot open periodic window evidence");
    const auto start=inventory(c,ds.size());
    Matrix previous,last;
    const auto report=run_periodic(c,p,[&](const Coupler& x){
        const auto now=observe(x,ds.size(),a);
        if(now.names!=physical.names||now.kinds!=physical.kinds)throw std::logic_error("Periodic physical channel identity changed");
        return now.values;
    },o,[&](const PeriodicReport& r){
        if(r.accepted_steps>200000)throw TrialFailure("Periodic accepted-step budget");
        previous=std::move(last);last=r.last_cycle;
        const auto inv=inventory(c,ds.size());
        const double dv=inv.first-start.first,other=inv.second-start.second;
        if(!std::isfinite(dv)||!std::isfinite(other))throw TrialFailure("Nonfinite periodic inventory");
        history<<r.cycles<<','<<r.stable_cycles<<',';
        if(std::isfinite(r.worst_scaled_error))
            history<<r.worst_scaled_error<<','<<r.worst_phase+1<<','<<channels.names.at(r.worst_channel);
        else history<<",,";
        history<<','<<r.accepted_steps<<','<<r.rejected_steps<<','<<dv<<','<<other<<','<<dv-other<<'\n';
        if(!history)throw std::runtime_error("Cannot write periodic convergence history");
        std::cout<<std::setprecision(17)<<"eon_diag periodic "<<r.cycles<<' '<<p.max_cycles<<' '<<r.accepted_steps<<' '<<r.rejected_steps<<' '<<c.time_s()<<std::endl;
        std::cout<<"progress "<<r.cycles<<'/'<<p.max_cycles<<std::endl;
    },[&](const Coupler& accepted,const StepReport& step,std::size_t beat,std::size_t phase,std::size_t window){
        for(std::size_t i=0;i<ds.size();++i){
            std::size_t count=0;const char* kind=nullptr;
            if(const auto* z=dynamic_cast<const Cardio0DAdapter*>(&accepted.model(i))){
                z->validate_checkpoint_time(step.end_s);count=z->last_native_substeps();kind="0d";
            }else if(const auto* a=dynamic_cast<const Cardio1DAdapter*>(&accepted.model(i))){
                a->validate_checkpoint_time(step.end_s);count=a->last_native_substeps();kind="1d";
            }else continue; // direct storage is not a native integration backend
            if(!count)throw TrialFailure("Missing accepted native substep evidence");
            grid<<beat<<','<<phase<<','<<window<<','<<step.start_s<<','<<step.end_s<<','
                <<step.rejected_steps<<','<<i<<','<<kind<<','<<count<<'\n';
        }
        if(!grid)throw std::runtime_error("Cannot write periodic window evidence");
    });
    grid.close();if(!grid)throw std::runtime_error("Cannot close periodic window evidence");
    history.close();if(!history)throw std::runtime_error("Cannot write periodic convergence history");
    const auto stop=inventory(c,ds.size());
    const double budget=(stop.first-start.first)-(stop.second-start.second);
    if(!std::isfinite(budget))throw TrialFailure("Nonfinite periodic mass budget");
    if(!previous.empty())write_cycle(out/"periodic_previous.csv",previous,report.phase_s,channels);
    write_cycle(out/"periodic_last.csv",last,report.phase_s,channels);
    std::ofstream map(out/"periodic_channels.csv");
    map<<std::setprecision(17)<<"channel,kind,abs_tol,junction\n";
    for(std::size_t k=0;k<channels.names.size();++k)
        map<<channels.names[k]<<','<<channels.kinds[k]<<','<<channels.abs[k]<<','<<channels.junctions[k]<<'\n';
    map.close();if(!map)throw std::runtime_error("Cannot write periodic channels");
    std::ofstream meta(out/"periodic.json");
    meta<<std::setprecision(17)<<"{\"converged\":"<<(report.converged?"true":"false")
        <<",\"cycles\":"<<report.cycles<<",\"stable_cycles\":"<<report.stable_cycles
        <<",\"required_stable_cycles\":"<<p.consecutive<<",\"max_cycles\":"<<p.max_cycles
        <<",\"period_s\":"<<p.period_s<<",\"phases\":"<<p.phases
        <<",\"relative\":"<<p.relative<<",\"worst_scaled_error\":";
    if(std::isfinite(report.worst_scaled_error))meta<<report.worst_scaled_error;else meta<<"null";
    meta<<",\"worst_phase\":"<<report.worst_phase<<",\"worst_channel\":"<<report.worst_channel
        <<",\"accepted_steps\":"<<report.accepted_steps<<",\"rejected_steps\":"<<report.rejected_steps
        <<",\"inventory_change_m3\":"<<stop.first-start.first<<",\"external_inward_m3\":"<<stop.second-start.second
        <<",\"global_budget_m3\":"<<budget<<",\"previous_available\":"<<(!previous.empty()?"true":"false")<<"}\n";
    meta.close();if(!meta)throw std::runtime_error("Cannot write periodic receipt");
    std::ofstream done(out/"complete.json");
    done<<"{\"status\":\"completed\",\"mode\":\"periodic\",\"converged\":"<<(report.converged?"true":"false")<<"}\n";
    done.close();if(!done)throw std::runtime_error("Cannot write completion receipt");
}
} // namespace eon::cardio::coupling
