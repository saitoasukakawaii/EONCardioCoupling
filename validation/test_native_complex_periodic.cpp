// VAL-10c3a: distinct coarse seven-vessel full-field periodic qualification.
// Loader and port mapping derived from the accepted VAL-10c2 fixture; that
// existing test is unchanged. The new preparation is explicitly reduced.
#include "../tests/native_fixture.hpp"
#include <eoncardiocoupling/full_field_periodic.hpp>
#include <sstream>
#include <filesystem>
#include <locale>
#include <map>
#include <set>
using namespace native_fixture;
namespace fs=std::filesystem;
namespace {
constexpr double period=.8,prep_dt=.0008,full_dt=.00015;
constexpr std::size_t phases=40,prep_budget=100,full_budget=20;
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
PeriodicOptions controls(const Physical& z,double max_h,std::size_t budget){
    PeriodicOptions p;p.period_s=period;p.phases=phases;p.max_step_s=max_h;
    p.max_cycles=budget;p.consecutive=2;p.pressure_abs_pa=.01*pa_per_mmhg;
    p.flow_abs_m3_s=1e-9;p.relative=1e-3;p.state_abs=z.abs;return p;
}
class History{
    std::ofstream history_,beats_;double origin_;std::size_t width_,count_=0;
    void row(std::size_t beat,std::size_t phase,double a,double b,const Vector& data){
        require(data.size()==width_,"periodic history width");
        history_<<beat<<','<<phase<<','<<a<<','<<b;
        for(double x:data){require(std::isfinite(x),"nonfinite history");history_<<','<<x;}history_<<'\n';
    }
public:
    History(const fs::path& path,const auto& c,const Layout& l,const Physical& z):
        origin_(c.time_s()),width_(l.joints.size()+z.names.size()){
        require(fs::create_directory(path),"new history directory");
        history_.open(path/"history.csv");beats_.open(path/"beats.csv");
        require(bool(history_)&&bool(beats_),"open history");
        for(auto* s:{&history_,&beats_}){s->imbue(std::locale::classic());*s<<std::setprecision(17);}
        history_<<"beat,phase,t0_s,t1_s";
        for(const auto& j:l.joints)history_<<",p/"<<j.name;
        std::size_t ports=0;
        for(std::size_t i=0;i<l.dimensions.size();++i)
            for(std::size_t k=0;k<c.model(i).port_count();++k){history_<<",q/d"<<i<<"/p"<<k;++ports;}
        width_+=ports;for(const auto& n:z.names)history_<<','<<n;history_<<'\n';
        beats_<<"beat,stable_cycles,worst_scaled_error,accepted_steps,rejected_steps,converged\n";
        Vector first=c.pressure_pa();first.insert(first.end(),ports,0.);
        first.insert(first.end(),z.values.begin(),z.values.end());row(0,0,origin_,origin_,first);
        history_.flush();beats_.flush();require(bool(history_)&&bool(beats_),"initial evidence");
    }
    void append(const PeriodicReport& r){
        require(r.cycles==++count_&&r.last_cycle.size()==phases&&r.phase_s.size()==phases,"completed beat identity");
        for(std::size_t j=0;j<phases;++j){
            const double a=origin_+period*(double(r.cycles-1)+double(j)/phases);
            const double b=origin_+period*(double(r.cycles-1)+double(j+1)/phases);
            require(b>a&&r.phase_s[j]==period*(double(j+1)/phases),"registered phase grid");
            row(r.cycles,j+1,a,b,r.last_cycle[j]);
        }
        beats_<<r.cycles<<','<<r.stable_cycles<<','<<(r.cycles==1?-1.:r.worst_scaled_error)<<','
              <<r.accepted_steps<<','<<r.rejected_steps<<','<<int(r.converged)<<'\n';
        history_.flush();beats_.flush();require(bool(history_)&&bool(beats_),"complete beat evidence");
        std::cout<<"completed beat "<<r.cycles<<" error="<<r.worst_scaled_error
                 <<" stable="<<r.stable_cycles<<" windows="<<r.accepted_steps<<" retries="<<r.rejected_steps<<std::endl;
    }
};
void checkpoint(const fs::path& p,const FullFieldCoupler& c){
    std::ofstream out(p,std::ios::binary);require(bool(out),"open native checkpoint");
    c.save_checkpoint(out);out.close();require(bool(out),"write native checkpoint");
}
}
int main(int argc,char** argv)try{
    if(argc!=3)throw std::invalid_argument("usage: test_native_complex_periodic manifest.json NEW_OUTPUT");
    auto c=load(YAML::LoadFile(argv[1]));const auto& l=c.layout;
    std::size_t cells=0;for(const auto& d:l.cells)for(const auto& v:d)cells+=v.second;
    require(cells==29,"registered 29-cell fixture");
    Coupler reduced(std::move(c.models),l.joints);
    const auto z=physical(reduced,l);const double v0=inventory(reduced,l);
    const fs::path dir(argv[2]);require(fs::create_directory(dir),"new evidence directory");
    Options ro;ro.waveform=Waveform::held;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    auto prep=controls(z,prep_dt,prep_budget);
    History pre(dir/"preparation",reduced,l,z);
    const auto p=run_periodic(reduced,prep,[&](const Coupler& x){return physical(x,l).values;},ro,
                              [&](const PeriodicReport& x){pre.append(x);});
    require(p.converged&&p.stable_cycles>=2&&p.cycles>=3,"reduced preparation did not converge");
    require(std::abs(inventory(reduced,l)-v0)<=1e-9,"preparation inventory drift");
    FullFieldCoupler full(copy_models(reduced,l.dimensions.size()),joints(l,reduced.pressure_pa()),reduced.time_s());
    const auto fz=physical(full,l);const auto rz=physical(reduced,l);
    require(fz.names==z.names&&fz.abs==z.abs&&fz.values==rz.values&&full.pressure_pa()==reduced.pressure_pa(),
            "identical prepared physical state");
    checkpoint(dir/"full-start.chk",full);
    History out(dir/"full",full,l,fz);
    const auto f=run_full_field_periodic(full,controls(fz,full_dt,full_budget),
        [&](const FullFieldCoupler& x){return physical(x,l).values;},fo,
        [&](const FullFieldCoupler& x){return .4*cfl(x,l);},[&](const PeriodicReport& x){out.append(x);});
    require(f.converged&&f.stable_cycles>=2&&f.cycles>=3,"full-field periodic budget exhausted");
    require(std::abs(inventory(full,l)-v0)<=1e-9,"full-field inventory drift");
    checkpoint(dir/"full-converged.chk",full);
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
