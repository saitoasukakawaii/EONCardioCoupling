// VAL-10c2: phase-local continuous full/reduced trajectories on the same
// registered seven-vessel closed circuit. Each pair starts at the identical
// native accepted state; neither trajectory is reseeded within a probe.
#include "../tests/native_fixture.hpp"
#include <eoncardiocoupling/full_field.hpp>
#include <filesystem>
#include <locale>
#include <map>
#include <set>
using namespace native_fixture;
namespace fs=std::filesystem;
namespace {
constexpr double phases[]={.1,.3,.5,.7};
constexpr std::size_t probe_steps=16;
constexpr double dt_cap=5e-5,warm_cap=.0008;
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
std::size_t substeps(const auto& c,const Layout& l,std::size_t i){
    return l.dimensions[i]=="0d"?zero(c,i).last_native_substeps():one(c,i).last_native_substeps();
}
double interval(double t,double stop,double cap){
    const auto remaining=stop-t;
    const auto h=remaining<=cap?remaining:(remaining<=2*cap?.5*remaining:cap);
    require(std::isfinite(h)&&h>0&&t+h>t&&t+h<=stop,"invalid interval");return h;
}
void row(std::ostream& out,std::size_t probe,std::size_t step,std::size_t domain,const std::string& obj,
         std::size_t index,const char* kind,double full,double reduced){
    require(obj.find_first_of(",\r\n")==std::string::npos&&std::isfinite(full)&&std::isfinite(reduced),"invalid field sample");
    out<<probe<<','<<step<<','<<domain<<','<<obj<<','<<index<<','<<kind<<','<<full<<','<<reduced<<'\n';
}
void snapshot(std::ostream& out,const Layout& l,const FullFieldCoupler& f,const Coupler& r,std::size_t probe,std::size_t step){
    for(std::size_t i=0;i<l.dimensions.size();++i){
        if(l.dimensions[i]=="0d"){
            const auto& a=zero(f,i).state();const auto& b=zero(r,i).state();
            auto nodes=l.nodes[i],edges=l.branches[i];
            require(a.motion.empty()&&a.ppc.empty()&&b.motion.empty()&&b.ppc.empty(),"unsupported cardiac mechanics");
            auto put=[&](const Vector& x,const Vector& y,const auto& names,const char* kind,double factor){
                require(x.size()==y.size()&&x.size()==names.size(),"native 0D shape");
                for(std::size_t j=0;j<x.size();++j)row(out,probe,step,i,names[j],j,kind,x[j]*factor,y[j]*factor);
            };
            put(a.p,b.p,nodes,"pressure_pa",pa_per_mmhg);put(a.v,b.v,nodes,"volume_m3",m3_per_ml);
            put(a.q,b.q,edges,"flow_m3_s",m3_per_ml);
        }else{
            const auto a=one(f,i).network().committedFields(),b=one(r,i).network().committedFields();
            require(a.size()==l.cells[i].size()&&b.size()==a.size(),"native vessel count");
            std::set<std::string> seen;
            for(std::size_t v=0;v<a.size();++v){
                require(a[v].label==b[v].label&&seen.insert(a[v].label).second,"native field order");
                const auto n=l.cells[i].at(a[v].label);
                auto put=[&](const Vector& x,const Vector& y,const char* kind){
                    require(x.size()==n&&y.size()==n,"actual native cell count");
                    for(std::size_t j=0;j<n;++j)row(out,probe,step,i,a[v].label,j,kind,x[j],y[j]);
                };
                put(a[v].area,b[v].area,"area_m2");put(a[v].flow,b[v].flow,"flow_m3_s");
                require(a[v].previousArea.size()==b[v].previousArea.size(),"native history shape");
                if(!a[v].previousArea.empty())put(a[v].previousArea,b[v].previousArea,"previous_area_m2");
            }
        }
    }
}
void verify_committed(const Layout& l,const FullFieldCoupler& c,const FullFieldReport& report){
    require(report.field_state.size()==l.dimensions.size(),"full-field solution shape");
    for(std::size_t i=0;i<l.dimensions.size();++i){
        const auto& x=report.field_state[i];
        if(l.dimensions[i]=="0d"){
            const auto& s=zero(c,i).state();const auto n=s.p.size(),m=s.q.size();
            require(s.v.size()==n&&x.size()==2*n+m,"single BE full-field unknown layout");
            for(std::size_t j=0;j<n;++j)require(s.p[j]==x[j]&&s.v[j]==x[n+j],"accepted 0D p/v not globally solved");
            for(std::size_t j=0;j<m;++j)require(std::abs(s.q[j]-x[2*n+j])<=1e-9,"accepted 0D flow not globally solved");
        }else{
            const auto v=one(c,i).network().committedFields();
            std::size_t n=0,j=0;for(const auto& q:v)n+=q.area.size();
            require(x.size()==2*n,"single FV full-field unknown layout");
            for(const auto& q:v)for(std::size_t k=0;k<q.area.size();++k,++j)
                require(q.area[k]==x[j]&&q.flow[k]==x[n+j],"accepted FV state not globally solved");
        }
    }
}
}
int main(int argc,char** argv)try{
    if(argc!=3)throw std::invalid_argument("usage: test_native_complex_full_reduced manifest.json NEW_OUTPUT");
    const auto doc=YAML::LoadFile(argv[1]);auto c=load(doc);const auto& l=c.layout;
    Coupler warm(std::move(c.models),l.joints);
    Options ro;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;ro.waveform=Waveform::held;
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    const fs::path path=argv[2];require(fs::create_directory(path),"new evidence directory required");
    std::ofstream steps(path/"steps.csv"),fields(path/"fields.csv"),ports(path/"ports.csv"),domains(path/"domains.csv");
    for(auto* o:{&steps,&fields,&ports,&domains}){require(bool(*o),"evidence output");o->imbue(std::locale::classic());*o<<std::setprecision(17);}
    steps<<"probe,step,t0_s,t1_s,cfl_full_s,cfl_reduced_s,full_newton,full_internal,reduced_newton\n";
    fields<<"probe,step,domain,object,index,quantity,full,reduced\n";
    ports<<"probe,step,junction,domain,port,pressure_full_pa,pressure_reduced_pa,inward_full_m3,inward_reduced_m3,work_full_j,work_reduced_j\n";
    domains<<"probe,step,domain,substeps_full,substeps_reduced,external_full_m3,external_reduced_m3\n";
    std::size_t warm_steps=0;
    for(std::size_t p=0;p<4;++p){
        // Warmup is one distinct coarse-mesh reduced transient. Each local
        // comparison uses clones; it cannot perturb subsequent predecessors.
        while(warm.time_s()<phases[p]){
            const double h=interval(warm.time_s(),phases[p],std::min(warm_cap,.4*cfl(warm,l)));
            const auto s=warm.step_with_retry(h,std::min(h,1e-9),ro,18);
            require(s.end_s<=phases[p]&&++warm_steps<20000,"warmup horizon/budget");
        }
        auto r=warm.clone();FullFieldCoupler f(copy_models(warm,l.dimensions.size()),joints(l,warm.pressure_pa()),warm.time_s());
        require(r.pressure_pa()==f.pressure_pa()&&r.time_s()==f.time_s(),"common initial state clock");
        snapshot(fields,l,f,r,p,0);
        for(std::size_t k=1;k<=probe_steps;++k){
            const double t=f.time_s(),df=cfl(f,l),dr=cfl(r,l);
            require(t==r.time_s(),"paired clock");
            const double h=std::min(dt_cap,.4*std::min(df,dr)),target=t+h;
            require(h>0&&target>t&&h<.0002,"one-substep grid");
            Vector ef,er;
            for(std::size_t i=0;i<l.dimensions.size();++i){ef.push_back(external(f,l,i));er.push_back(external(r,l,i));}
            const auto a=f.step(h,fo);const auto b=r.step(h,ro);
            require(a.start_s==t&&b.start_s==t&&a.end_s==target&&b.end_s==target&&f.time_s()==target&&r.time_s()==target,
                    "paired accepted clocks");
            require(a.max_scaled_internal_residual<=fo.internal_tol,"full nonlinear acceptance");
            verify_committed(l,f,a);
            steps<<p<<','<<k<<','<<t<<','<<target<<','<<df<<','<<dr<<','<<a.newton_iterations<<','
                 <<a.max_scaled_internal_residual<<','<<b.newton_iterations<<'\n';
            for(std::size_t i=0;i<l.dimensions.size();++i){
                f.model(i).validate_checkpoint_time(target);r.model(i).validate_checkpoint_time(target);
                const auto af=substeps(f,l,i),ar=substeps(r,l,i);
                require(af==1&&ar==1,"native grids diverged or hidden subcycling");
                domains<<p<<','<<k<<','<<i<<','<<af<<','<<ar<<','<<external(f,l,i)-ef[i]<<','<<external(r,l,i)-er[i]<<'\n';
            }
            for(std::size_t j=0;j<l.joints.size();++j)for(const auto& e:l.joints[j].ports){
                const double pf=a.pressure_pa.at(j),pr=b.pressure_pa.at(j),vf=a.inward_volume_m3.at(e.model).at(e.port),vr=b.inward_volume_m3.at(e.model).at(e.port);
                ports<<p<<','<<k<<','<<l.joints[j].name<<','<<e.model<<','<<e.port<<','<<pf<<','<<pr<<','<<vf<<','<<vr<<',';
                if(l.dimensions[e.model]=="1d")ports<<one(f,e.model).last_inward_pressure_work_j().at(e.port)<<','
                    <<one(r,e.model).last_inward_pressure_work_j().at(e.port);
                else ports<<','; // 0D work is reconstructed from held pressure and exchange
                ports<<'\n';
            }
            snapshot(fields,l,f,r,p,k);
        }
        require(bool(steps)&&bool(fields)&&bool(ports)&&bool(domains),"write evidence");
        std::cout<<"completed phase probe "<<p+1<<"/4, warmup time "<<warm.time_s()<<std::endl;
    }
    for(auto* o:{&steps,&fields,&ports,&domains}){o->close();require(bool(*o),"close evidence");}
    std::cout<<"64 paired native windows, new coarse-graph warmup "<<warm_steps<<" windows\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
