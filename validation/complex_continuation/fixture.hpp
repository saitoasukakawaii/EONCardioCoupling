#pragma once
// VAL-10c3b/c4a: matched-grid whole-beat continuation and mid-beat restart.
// The loader/physical observer are derived unchanged from VAL-10c3a; that
// accepted benchmark is not rebuilt or rerun by this executable.
#include "../../tests/native_fixture.hpp"
#include <eoncardiocoupling/full_field_periodic.hpp>
#include <sstream>
#include <filesystem>
#include <locale>
#include <map>
#include <set>
using namespace native_fixture;
namespace fs=std::filesystem;
namespace {
constexpr double period=.8,max_dt=.00015;
constexpr std::size_t phases=40,mid_phase=20,phase_step_budget=20000;
struct Layout{
    std::vector<std::string> dimensions;
    std::vector<std::vector<std::string>> nodes,branches;
    std::vector<std::map<std::string,std::size_t>> cells;
    std::vector<Junction> joints;
};
struct Case{Layout layout;std::vector<std::unique_ptr<Model>> models;};
Case load(const YAML::Node& d){
    require(d["version"].as<int>()==1,"manifest schema");
    const auto ds=d["domains"],js=d["junctions"],s=d["settings"];
    require(ds.size()==10&&js.size()==10&&s["hr"].as<double>()==75.,"registered complex topology");
    Case c;
    auto& l=c.layout;
    std::set<std::string> all_vessels;
    for(const auto& domain:ds){
        const auto kind=domain["dimension"].as<std::string>();
        l.dimensions.push_back(kind);l.nodes.emplace_back();l.branches.emplace_back();l.cells.emplace_back();
        if(kind=="0d"){
            auto cfg=eon::cardio::parse_yaml(YAML::Dump(domain["config"]));
            for(const auto& n:cfg.nodes)l.nodes.back().push_back(n.name);
            for(const auto& b:cfg.branches)l.branches.back().push_back(b.name);
            c.models.push_back(std::make_unique<Cardio0DAdapter>(std::move(cfg),
                domain["ports"].as<std::vector<std::string>>(),.0002));
        }else if(kind=="1d"){
            for(const auto& v:domain["config"]["network"]){
                auto name=v["label"].as<std::string>();auto n=v["M"].as<std::size_t>();
                require(n>=2&&n<=8&&all_vessels.insert(name).second,"registered coarse vessel layout");
                l.cells.back().emplace(name,n);
            }
            auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(domain["config"]);
            const auto ids=domain["ports"].as<std::vector<std::size_t>>();
            require(ids.size()==net->ports().size()&&net->supportsFixedFields(),"native fixed field compatibility");
            for(std::size_t j=0;j<ids.size();++j)require(ids[j]==net->ports()[j].node,"native port order");
            c.models.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
        }else throw std::invalid_argument("unexpected domain type");
    }
    require(all_vessels==std::set<std::string>{"aorta","artery1","artery2","vein1","vein2","pulmArtery","pulmVein"},
            "registered vessel set");
    for(const auto& j:js){
        Junction x{j["name"].as<std::string>(),{},j["initial_pressure_pa"].as<double>()};
        for(const auto& p:j["ports"])x.ports.push_back({p["model"].as<std::size_t>(),p["port"].as<std::size_t>()});
        l.joints.push_back(std::move(x));
    }
    return c;
}
std::vector<std::unique_ptr<Model>> copy_models(const auto& c,std::size_t n){
    std::vector<std::unique_ptr<Model>> m;
    for(std::size_t i=0;i<n;++i)m.push_back(c.model(i).clone());return m;
}
std::vector<Junction> joints(const Layout& l,const Vector& pressure){
    auto j=l.joints;require(j.size()==pressure.size(),"junction pressure layout");
    for(std::size_t i=0;i<j.size();++i)j[i].initial_pressure_pa=pressure[i];return j;
}
const Cardio0DAdapter& zero(const auto& c,std::size_t i){return dynamic_cast<const Cardio0DAdapter&>(c.model(i));}
const Cardio1DAdapter& one(const auto& c,std::size_t i){return dynamic_cast<const Cardio1DAdapter&>(c.model(i));}
double cfl(const auto& c,const Layout& l){
    double cap=1e20;
    for(std::size_t i=0;i<l.dimensions.size();++i)if(l.dimensions[i]=="1d"){
        const double h=one(c,i).network().maxDt();
        require(std::isfinite(h)&&h>0,"native CFL limit");cap=std::min(cap,h);
    }return cap;
}
double external(const auto& c,const Layout& l,std::size_t i){
    return l.dimensions[i]=="0d"?zero(c,i).other_external_inward_m3():0.;
}

struct Physical{
    Vector values,abs;
    std::vector<std::string> names;
};
Physical physical(const auto& c,const Layout& l){
    Physical z;
    auto put=[&](const std::string& name,double value,double tol){
        require(name.find_first_of(",\r\n")==std::string::npos&&std::isfinite(value),"invalid physical observation");
        z.names.push_back(name);z.values.push_back(value);z.abs.push_back(tol);
    };
    for(std::size_t i=0;i<l.dimensions.size();++i){
        const auto prefix="d"+std::to_string(i)+"/";
        c.model(i).validate_checkpoint_time(c.time_s());
        if(l.dimensions[i]=="0d"){
            const auto& a=zero(c,i).state();
            const auto& ns=l.nodes[i];const auto& es=l.branches[i];
            require(a.motion.empty()&&a.ppc.empty()&&a.p.size()==ns.size()&&a.v.size()==ns.size()&&a.q.size()==es.size(),
                    "complete supported lumped state");
            for(std::size_t j=0;j<ns.size();++j){
                put(prefix+ns[j]+"/p",a.p[j]*pa_per_mmhg,.01*pa_per_mmhg);
                put(prefix+ns[j]+"/v",a.v[j]*m3_per_ml,5e-9);
            }
            for(std::size_t j=0;j<es.size();++j)put(prefix+es[j]+"/q",a.q[j]*m3_per_ml,1e-8);
            const double e=external(c,l,i);require(e==0.,"closed graph external supply");
            put(prefix+"external",e,1e-15);
        }else{
            const auto& net=one(c,i).network();
            const auto fields=net.committedFields();
            require(fields.size()==l.cells[i].size(),"native vessel count");
            std::set<std::string> seen;
            for(const auto& f:fields){
                const auto n=l.cells[i].at(f.label);
                require(seen.insert(f.label).second&&f.area.size()==n&&f.flow.size()==n&&f.previousArea.empty(),
                        "complete elastic fixed-field state");
                for(std::size_t j=0;j<n;++j){
                    const auto key=prefix+f.label+"/"+std::to_string(j)+"/";
                    require(f.area[j]>0.,"positive native cell area");
                    put(key+"a",f.area[j],1e-9);put(key+"q",f.flow[j],1e-9);
                }
            }
            put(prefix+"native_volume",net.volume(),1e-9);
        }
    }
    require(std::set<std::string>(z.names.begin(),z.names.end()).size()==z.names.size(),"duplicate state channel");
    return z;
}
double inventory(const auto& c,const Layout& l){
    long double v=0.;
    for(std::size_t i=0;i<l.dimensions.size();++i){
        if(l.dimensions[i]=="0d"){
            for(double x:zero(c,i).state().v)v+=static_cast<long double>(x)*m3_per_ml;
        }else v+=one(c,i).network().volume();
    }
    require(std::isfinite(double(v))&&v>0.,"invalid native inventory");return double(v);
}

std::string serialized(const FullFieldCoupler& c){
    std::ostringstream out;c.save_checkpoint(out);require(bool(out),"serialize checkpoint");return out.str();
}
void save(const fs::path& p,const std::string& bytes){
    std::ofstream out(p,std::ios::binary);require(bool(out),"open checkpoint");
    out.write(bytes.data(),static_cast<std::streamsize>(bytes.size()));out.close();require(bool(out),"write checkpoint");
}
FullFieldCoupler restore(const YAML::Node& doc,const std::string& bytes){
    auto fresh=load(doc);FullFieldCoupler c(std::move(fresh.models),fresh.layout.joints);
    std::istringstream in(bytes);c.load_checkpoint(in);
    require(serialized(c)==bytes,"nonexact checkpoint roundtrip");return c;
}
std::size_t substeps(const auto& c,const Layout& l,std::size_t i){
    return l.dimensions[i]=="0d"?zero(c,i).last_native_substeps():one(c,i).last_native_substeps();
}
double domain_volume(const auto& c,const Layout& l,std::size_t i){
    if(l.dimensions[i]=="1d")return one(c,i).network().volume();
    const auto& v=zero(c,i).state().v;
    return m3_per_ml*std::accumulate(v.begin(),v.end(),0.);
}
double interval(double t,double stop,double cap){
    const double remaining=stop-t;
    const double h=remaining<=cap?remaining:(remaining<=2*cap?.5*remaining:cap);
    require(std::isfinite(h)&&h>0&&t+h>t&&t+h<=stop,"unrepresentable paired step");
    return h;
}
void check_report(const auto& c,const auto& r,const Layout& l,double t,double target){
    require(r.start_s==t&&r.end_s==target&&c.time_s()==target&&r.rejected_steps==0,
            "matched accepted clock/retry");
    require(r.inward_volume_m3.size()==l.dimensions.size()&&r.pressure_pa==c.pressure_pa(),"accepted report shape");
    for(std::size_t i=0;i<l.dimensions.size();++i){
        c.model(i).validate_checkpoint_time(target);
        require(substeps(c,l,i)==1&&r.inward_volume_m3[i].size()==c.model(i).port_count(),
                "one native BE/FV step per window");
    }
}
struct PhaseFile{
    std::ofstream out;
    PhaseFile(const fs::path& path,const auto& c,const Layout& l,const Physical& z):out(path){
        require(bool(out),"open phase evidence");out.imbue(std::locale::classic());out<<std::setprecision(17);
        out<<"beat,phase,t0_s,t1_s";
        for(const auto& j:l.joints)out<<",p/"<<j.name;
        for(std::size_t i=0;i<l.dimensions.size();++i)
            for(std::size_t j=0;j<c.model(i).port_count();++j)out<<",q/d"<<i<<"/p"<<j;
        for(const auto& n:z.names)out<<','<<n;out<<'\n';
    }
    void row(std::size_t phase,double t0,double t1,const auto& c,const Layout& l,const Matrix& vol){
        out<<1<<','<<phase<<','<<t0<<','<<t1;
        for(double p:c.pressure_pa())out<<','<<p;
        for(const auto& vs:vol)for(double v:vs)out<<','<<(phase?v/(t1-t0):0.);
        for(double v:physical(c,l).values)out<<','<<v;out<<'\n';out.flush();
        require(bool(out),"write phase evidence");
    }
};
// Record actual native endpoints for every accepted window; no diagnostic
// rerun, reconstructed field, or solver-generated energy receipt.
struct AcceptedStateFile{
    std::ofstream out;
    std::vector<std::string> names;
    AcceptedStateFile(const fs::path& path,const Physical& z):out(path),names(z.names){
        require(bool(out),"open accepted state evidence");
        out.imbue(std::locale::classic());out<<std::setprecision(17);
        out<<"phase,window,t_s";
        for(const auto* side:{"full","reduced"})for(const auto& name:names)
            out<<','<<side<<'/'<<name;
        out<<'\n';
    }
    void row(std::size_t phase,std::size_t window,double time,const FullFieldCoupler& f,const Coupler& r,const Layout& l){
        require(f.time_s()==time&&r.time_s()==time,"accepted state clock");
        const auto a=physical(f,l),b=physical(r,l);
        require(a.names==names&&b.names==names,"accepted state layout");
        out<<phase<<','<<window<<','<<time;
        for(double v:a.values)out<<','<<v;
        for(double v:b.values)out<<','<<v;
        out<<'\n';require(bool(out),"write accepted native state");
    }
    void flush(){out.flush();require(bool(out),"flush accepted state evidence");}
};
Matrix volumes(const auto& c,const Layout& l){
    Matrix v;for(std::size_t i=0;i<l.dimensions.size();++i)v.emplace_back(c.model(i).port_count(),0.);return v;
}
void add(Matrix& total,const Matrix& increment){
    require(total.size()==increment.size(),"phase domain layout");
    for(std::size_t i=0;i<total.size();++i){
        require(total[i].size()==increment[i].size(),"phase port layout");
        for(std::size_t j=0;j<total[i].size();++j)total[i][j]+=increment[i][j];
    }
}
}
