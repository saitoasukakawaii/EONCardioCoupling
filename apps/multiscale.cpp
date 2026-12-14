// Native graph manifest consumer. All output comes from accepted native states.
#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <eoncardiocoupling/storage_port.hpp>
#include "multiscale_periodic.hpp"
#include "multiscale_options.hpp"
#include <yaml-cpp/yaml.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <sstream>
using namespace eon::cardio::coupling;
namespace fs=std::filesystem;
void check(bool ok,const char* message){if(!ok)throw std::invalid_argument(message);}
int main(int argc,char** argv)try{
    if(argc==2&&std::string(argv[1])=="--coupling-options-version"){std::cout<<"EON_MULTISCALE_CONTROLS_1\n";return 0;}
    check(argc==3,"usage: eon-multiscale manifest.json output-directory");
    const auto doc=YAML::LoadFile(argv[1]), s=doc["settings"], ds=doc["domains"], js=doc["junctions"];
    check(doc["version"].as<int>()==1&&ds.IsSequence()&&js.IsSequence()&&ds.size()>1&&ds.size()<=256&&js.size()>0&&js.size()<=512,"manifest shape");
    const double end=s["duration_s"].as<double>(),dt=s["macro_dt_s"].as<double>(),sub=s["max_0d_dt_s"].as<double>();
    const auto stride=s["field_stride"].as<std::size_t>();
    check(std::isfinite(end)&&std::isfinite(dt)&&std::isfinite(sub)&&end>0&&dt>0&&sub>0&&end/dt<=100000&&stride>0,"time settings");
    const auto options=multiscale_options(s,static_cast<bool>(s["periodic"]));
    std::vector<std::unique_ptr<Model>> models;
    std::vector<eon::cardio::Config> zero_configs;
    std::vector<std::size_t> config_index;
    for(const auto& d:ds){
        const auto kind=d["dimension"].as<std::string>();
        if(kind=="0d"){
            auto cfg=eon::cardio::parse_yaml(YAML::Dump(d["config"]));
            config_index.push_back(zero_configs.size());zero_configs.push_back(cfg);
            models.push_back(std::make_unique<Cardio0DAdapter>(std::move(cfg),d["ports"].as<std::vector<std::string>>(),sub));
        }else if(kind=="storage"){
            const auto cfg=d["config"];const auto type=cfg["type"].as<std::string>();
            const bool passive=type=="C";check(passive||type=="Chamber","unsupported direct storage");
            auto activation=StorageActivation::passive;
            if(!passive){const auto act=cfg["activation"].as<std::string>();
                check(act=="liang_atrium"||act=="liang_ventricle","unsupported storage activation");
                activation=act=="liang_atrium"?StorageActivation::liang_atrium:StorageActivation::liang_ventricle;}
            const double ep=passive?1./cfg["C"].as<double>():cfg["Ep"].as<double>();
            models.push_back(std::make_unique<PressureStorage>(ep,passive?0.:cfg["Ea"].as<double>(),cfg["V0"].as<double>(),cfg["Vinit"].as<double>(),cfg["hr"].as<double>(),activation));
            config_index.push_back(0);
        }else if(kind=="1d"){
            auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(d["config"]);
            auto ids=d["ports"].as<std::vector<std::size_t>>();
            check(ids.size()==net->ports().size(),"1D port count differs from manifest");
            for(std::size_t k=0;k<ids.size();++k)check(ids[k]==net->ports()[k].node,"1D port order differs from manifest");
            config_index.push_back(0);
            models.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
        }else throw std::invalid_argument("unsupported native domain");
    }
    std::vector<Junction> junctions;
    for(const auto& j:js){
        double pressure=0.;
        if(j["storage_initial"]){
            const auto i=j["storage_initial"].as<std::size_t>();
            const auto* storage=dynamic_cast<const PressureStorage*>(models.at(i).get());
            check(storage!=nullptr,"invalid direct storage initial pressure");
            pressure=storage->pressure_pa();
            if(j["initial_pressure_pa"]&&!j["initial_pressure_pa"].IsNull())
                check(std::abs(j["initial_pressure_pa"].as<double>()-pressure)<1e-6,"explicit initial pressure inconsistent with storage");
        }else pressure=j["initial_pressure_pa"].as<double>();
        Junction x{j["name"].as<std::string>(),{},pressure};
        for(const auto& p:j["ports"])x.ports.push_back({p["model"].as<std::size_t>(),p["port"].as<std::size_t>()});
        junctions.push_back(std::move(x));
    }
    Coupler c(std::move(models),junctions);
    fs::path out(argv[2]);
    check(!fs::exists(out)||fs::is_empty(out),"output directory must be new or empty");
    fs::create_directories(out);
    if(s["periodic"]){
        run_multiscale_periodic(c,junctions,ds,s,out,zero_configs,config_index,options);
        return 0;
    }
    std::ofstream interfaces(out/"interfaces.csv"), fields(out/"fields.csv"), lumped(out/"lumped.csv"), ledger(out/"ledger.csv"), exchanges(out/"exchanges.csv");
    check(interfaces&&fields&&lumped&&ledger&&exchanges,"cannot open output");
    for(auto* f:{&interfaces,&fields,&lumped,&ledger,&exchanges})*f<<std::setprecision(17);
    interfaces<<"time_s,junction,pressure_pa,residual_m3,iterations,rejected_steps\n";
    fields<<"time_s,domain,vessel,cell,x_m,area_m2,flow_m3_s,pressure_pa\n";
    lumped<<"time_s,domain,name,quantity,value_si\n";
    ledger<<"t0_s,t1_s,domain,delta_storage_m3,port_inward_m3,other_inward_m3,residual_m3\n";
    exchanges<<"t0_s,t1_s,junction,domain,port,inward_volume_m3\n";
    auto inventory=[&](){
        std::vector<double> v;
        for(std::size_t i=0;i<ds.size();++i){
            if(auto* z=dynamic_cast<const Cardio0DAdapter*>(&c.model(i)))v.push_back(z->storage_change_m3());
            else if(auto* storage=dynamic_cast<const PressureStorage*>(&c.model(i)))v.push_back(storage->storage_change_m3());
            else v.push_back(dynamic_cast<const Cardio1DAdapter&>(c.model(i)).network().volume());
        }return v;
    };
    auto external=[&](std::size_t i){
        auto* z=dynamic_cast<const Cardio0DAdapter*>(&c.model(i));return z?z->other_external_inward_m3():0.;
    };
    auto sample=[&](){
        for(std::size_t i=0;i<ds.size();++i){
            if(auto* z=dynamic_cast<const Cardio0DAdapter*>(&c.model(i))){
                const auto& cfg=zero_configs[config_index[i]];const auto& st=z->state();
                for(std::size_t k=0;k<cfg.nodes.size();++k){
                    lumped<<c.time_s()<<','<<i<<','<<cfg.nodes[k].name<<",pressure_pa,"<<st.p.at(k)*pa_per_mmhg<<'\n';
                    lumped<<c.time_s()<<','<<i<<','<<cfg.nodes[k].name<<",volume_m3,"<<st.v.at(k)*m3_per_ml<<'\n';
                }
                for(std::size_t k=0;k<cfg.branches.size();++k)lumped<<c.time_s()<<','<<i<<','<<cfg.branches[k].name<<",flow_m3_s,"<<st.q.at(k)*m3_per_ml<<'\n';
            }else if(auto* storage=dynamic_cast<const PressureStorage*>(&c.model(i))){
                const auto name=ds[i]["config"]["name"].as<std::string>();
                lumped<<c.time_s()<<','<<i<<','<<name<<",pressure_pa,"<<storage->pressure_pa()<<'\n';
                lumped<<c.time_s()<<','<<i<<','<<name<<",volume_m3,"<<storage->volume_m3()<<'\n';
            }else{
                const auto& net=dynamic_cast<const Cardio1DAdapter&>(c.model(i)).network();
                for(const auto& v:net.committedFields())for(std::size_t k=0;k<v.area.size();++k){
                    fields<<c.time_s()<<','<<i<<','<<v.label<<','<<k<<','<<v.positionM.at(k)<<','<<v.area[k]<<','<<v.flow.at(k)<<',';
                    if(!v.staticPressurePa.empty())fields<<v.staticPressurePa.at(k);
                    fields<<'\n';
                }
            }
        }
    };
    std::size_t count=0,windows=static_cast<std::size_t>(std::ceil(end/dt));
    std::size_t rejected=0,substeps=0,max_newton=0,linear_iterations=0;
    double last_dt=0.,last_residual=0.;std::size_t worst_j=0;
    sample();
    for(std::size_t k=1;k<=windows;++k){
        const double target=end*(static_cast<double>(k)/windows);
        while(c.time_s()<target){
            check(++count<=200000,"accepted step budget");
            const auto before=inventory();std::vector<double> ex;
            for(std::size_t i=0;i<ds.size();++i)ex.push_back(external(i));
            double h=target-c.time_s();StepReport r;
            try{r=c.step_with_retry(h,std::min(h,1e-9),options,18);}
            catch(const TrialFailure& e){std::ostringstream msg;msg<<std::setprecision(17)<<"Transient coupling failure at t="<<c.time_s()<<" requested_dt="<<h<<": "<<e.what();throw TrialFailure(msg.str());}
            rejected+=r.rejected_steps;max_newton=std::max(max_newton,r.newton_iterations);linear_iterations+=r.linear_iterations;last_dt=r.end_s-r.start_s;
            last_residual=0.;worst_j=0;
            for(std::size_t j=0;j<r.junction_volume_residual_m3.size();++j){const double a=std::abs(r.junction_volume_residual_m3[j]);if(a>last_residual){last_residual=a;worst_j=j;}}
            for(std::size_t i=0;i<ds.size();++i)if(auto* a=dynamic_cast<const Cardio1DAdapter*>(&c.model(i)))substeps+=a->last_native_substeps();
            const auto after=inventory();check(r.end_s<=target&&r.end_s>r.start_s,"invalid accepted clock");
            for(std::size_t j=0;j<junctions.size();++j)
                interfaces<<r.end_s<<','<<junctions[j].name<<','<<r.pressure_pa.at(j)<<','<<r.junction_volume_residual_m3.at(j)<<','<<r.newton_iterations<<','<<r.rejected_steps<<'\n';
            for(const auto& j:junctions)for(const auto& e:j.ports)
                exchanges<<r.start_s<<','<<r.end_s<<','<<j.name<<','<<e.model<<','<<e.port<<','<<r.inward_volume_m3.at(e.model).at(e.port)<<'\n';
            for(std::size_t i=0;i<ds.size();++i){
                const auto& v=r.inward_volume_m3.at(i);const double q=std::accumulate(v.begin(),v.end(),0.);
                const double dv=after[i]-before[i],other=external(i)-ex[i];
                ledger<<r.start_s<<','<<r.end_s<<','<<i<<','<<dv<<','<<q<<','<<other<<','<<dv-q-other<<'\n';
            }
        }
        if(k%stride==0||k==windows)sample();
        std::cout<<std::setprecision(17)<<"eon_diag transient "<<k<<' '<<windows<<' '<<count<<' '<<rejected<<' '<<c.time_s()<<' '<<last_dt<<' '<<substeps<<' '<<max_newton<<' '<<linear_iterations<<' '<<worst_j<<' '<<last_residual<<std::endl;
        std::cout<<"progress "<<k<<'/'<<windows<<std::endl;
    }
    check(c.time_s()==end,"incomplete time horizon");
    interfaces.close();fields.close();lumped.close();ledger.close();exchanges.close();
    check(interfaces&&fields&&lumped&&ledger&&exchanges,"output write failure");
    std::ofstream done(out/"complete.json");done<<"{\"status\":\"completed\",\"accepted_steps\":"<<count<<"}\n";done.close();
    check(bool(done),"completion receipt write failed");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
