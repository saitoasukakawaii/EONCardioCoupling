// VAL-10c3b/c4a: matched-grid whole-beat continuation and mid-beat restart.
// The loader/physical observer are derived unchanged from VAL-10c3a; that
// accepted benchmark is not rebuilt or rerun by this executable.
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
int main(int argc,char** argv)try{
    if(argc!=4)throw std::invalid_argument("usage: test_native_complex_continuation manifest.json accepted.chk NEW_OUTPUT");
    const auto doc=YAML::LoadFile(argv[1]);auto initial=load(doc);const auto& l=initial.layout;
    std::size_t cells=0;for(const auto& d:l.cells)for(const auto& v:d)cells+=v.second;
    require(cells==29,"registered 29-cell fixture");
    std::ifstream input(argv[2],std::ios::binary);require(bool(input),"open retained checkpoint");
    std::ostringstream bytes;bytes<<input.rdbuf();require(!input.bad()&&bool(bytes),"read retained checkpoint");
    const auto seed=bytes.str();require(!seed.empty(),"empty retained checkpoint");
    FullFieldCoupler full=restore(doc,seed);
    Coupler reduced(copy_models(full,l.dimensions.size()),joints(l,full.pressure_pa()),full.time_s());
    const auto fz=physical(full,l),rz=physical(reduced,l);
    require(fz.names==rz.names&&fz.values==rz.values&&full.pressure_pa()==reduced.pressure_pa(),"common restored seed");
    const double origin=full.time_s(),v0=inventory(full,l);
    const fs::path out(argv[3]);require(fs::create_directory(out),"new continuation evidence directory");
    save(out/"seed-roundtrip.chk",serialized(full));
    Options ro;ro.waveform=Waveform::held;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    PhaseFile ff(out/"full.csv",full,l,fz),rr(out/"reduced.csv",reduced,l,rz),rf(out/"replay.csv",full,l,fz);
    ff.row(0,origin,origin,full,l,volumes(full,l));rr.row(0,origin,origin,reduced,l,volumes(reduced,l));
    AcceptedStateFile accepted(out/"accepted_states.csv",fz);
    accepted.row(0,0,origin,full,reduced,l);accepted.flush();
    std::ofstream steps(out/"windows.csv"),ports(out/"ports.csv"),domains(out/"domains.csv");
    for(auto* s:{&steps,&ports,&domains}){require(bool(*s),"open raw evidence");s->imbue(std::locale::classic());*s<<std::setprecision(17);}
    steps<<"phase,window,t0_s,t1_s,cfl_full_s,cfl_reduced_s,full_newton,reduced_newton,full_internal,replayed\n";
    ports<<"phase,window,junction,domain,port,p_full_pa,p_reduced_pa,v_full_m3,v_reduced_m3,work_full_j,work_reduced_j\n";
    domains<<"phase,window,domain,substeps_full,substeps_reduced,substeps_replay,volume_full_before_m3,volume_full_after_m3,volume_reduced_before_m3,volume_reduced_after_m3,external_full_m3,external_reduced_m3\n";
    std::unique_ptr<FullFieldCoupler> replay;
    for(std::size_t p=1;p<=phases;++p){
        const double start=full.time_s(),stop=origin+period*(double(p)/phases);
        auto vf=volumes(full,l),vr=volumes(reduced,l),vp=volumes(full,l);
        std::size_t n=0;
        while(full.time_s()<stop){
            require(++n<=phase_step_budget,"paired phase budget");
            const double t=full.time_s(),cf=cfl(full,l),cr=cfl(reduced,l);
            require(t==reduced.time_s()&&(!replay||replay->time_s()==t),"paired clock before step");
            if(replay)require(cfl(*replay,l)==cf,"restored CFL changed");
            const double h=interval(t,stop,std::min(max_dt,.4*std::min(cf,cr))),target=t+h;
            Vector bf,br,ef,er;
            for(std::size_t i=0;i<l.dimensions.size();++i){
                bf.push_back(domain_volume(full,l,i));br.push_back(domain_volume(reduced,l,i));
                ef.push_back(external(full,l,i));er.push_back(external(reduced,l,i));
            }
            const auto a=full.step(h,fo);const auto b=reduced.step(h,ro);
            check_report(full,a,l,t,target);check_report(reduced,b,l,t,target);
            require(a.max_scaled_internal_residual<=fo.internal_tol,"full internal convergence");
            add(vf,a.inward_volume_m3);add(vr,b.inward_volume_m3);
            if(replay){
                const auto d=replay->step(h,fo);check_report(*replay,d,l,t,target);
                require(a.pressure_pa==d.pressure_pa&&a.inward_volume_m3==d.inward_volume_m3&&
                        a.field_state==d.field_state&&a.newton_iterations==d.newton_iterations&&
                        a.max_scaled_internal_residual==d.max_scaled_internal_residual&&
                        physical(full,l).values==physical(*replay,l).values,"nonexact restored accepted step");
                add(vp,d.inward_volume_m3);
            }
            accepted.row(p,n,target,full,reduced,l);
            steps<<p<<','<<n<<','<<t<<','<<target<<','<<cf<<','<<cr<<','<<a.newton_iterations<<','
                 <<b.newton_iterations<<','<<a.max_scaled_internal_residual<<','<<int(bool(replay))<<'\n';
            for(std::size_t i=0;i<l.dimensions.size();++i){
                domains<<p<<','<<n<<','<<i<<','<<substeps(full,l,i)<<','<<substeps(reduced,l,i)<<','
                       <<(replay?substeps(*replay,l,i):0)<<','<<bf[i]<<','<<domain_volume(full,l,i)<<','
                       <<br[i]<<','<<domain_volume(reduced,l,i)<<','<<external(full,l,i)-ef[i]<<','
                       <<external(reduced,l,i)-er[i]<<'\n';
            }
            for(std::size_t j=0;j<l.joints.size();++j)for(const auto& e:l.joints[j].ports){
                ports<<p<<','<<n<<','<<l.joints[j].name<<','<<e.model<<','<<e.port<<','
                     <<a.pressure_pa[j]<<','<<b.pressure_pa[j]<<','<<a.inward_volume_m3[e.model][e.port]<<','
                     <<b.inward_volume_m3[e.model][e.port]<<',';
                if(l.dimensions[e.model]=="1d"){
                    const auto wf=one(full,e.model).last_inward_pressure_work_j().at(e.port);
                    if(replay)require(wf==one(*replay,e.model).last_inward_pressure_work_j().at(e.port),"restored work changed");
                    ports<<wf<<','<<one(reduced,e.model).last_inward_pressure_work_j().at(e.port);
                }else ports<<',';
                ports<<'\n';
            }
        }
        require(full.time_s()==stop&&reduced.time_s()==stop,"exact phase completion");
        ff.row(p,start,stop,full,l,vf);rr.row(p,start,stop,reduced,l,vr);
        if(replay)rf.row(p,start,stop,*replay,l,vp);
        if(p==mid_phase){
            const auto mid=serialized(full);save(out/"mid.chk",mid);
            replay=std::make_unique<FullFieldCoupler>(restore(doc,mid));save(out/"mid-restored.chk",serialized(*replay));
            require(physical(full,l).values==physical(*replay,l).values&&full.pressure_pa()==replay->pressure_pa(),"midpoint restored state");
            // A midpoint sample with zero transport placeholders; subsequent
            // rows are a real second-half replay on the identical time grid.
            rf.row(0,stop,stop,*replay,l,volumes(*replay,l));
        }
        accepted.flush();steps.flush();ports.flush();domains.flush();require(bool(steps)&&bool(ports)&&bool(domains),"write raw ledger");
        std::cout<<"completed paired phase "<<p<<"/"<<phases<<", accepted windows "<<n<<std::endl;
    }
    require(replay&&serialized(full)==serialized(*replay),"nonexact final checkpoint after mid-beat restart");
    require(std::abs(inventory(full,l)-v0)<=1e-9&&std::abs(inventory(reduced,l)-v0)<=1e-9,"whole-beat inventory");
    save(out/"full-final.chk",serialized(full));save(out/"replay-final.chk",serialized(*replay));
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
