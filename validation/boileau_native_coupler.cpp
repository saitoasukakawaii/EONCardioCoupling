// VAL-09h: original prescribed inlet, external native 0D RCR loads,
// and the production pressure/volume Coupler. No embedded terminal solver.
#include "../tests/native_fixture.hpp"
#include <filesystem>
#include <locale>
#include <map>
#include <set>
#include <sstream>
using namespace native_fixture;
namespace fs=std::filesystem;
using eon::cardio1d::CoupledNetwork;
using eon::cardio1d::Control;
using eon::cardio1d::End;
using eon::cardio1d::PortCommand;
struct Inlet {
    Vector time,flow;
    double period;
    double at(double t)const{
        const double phase=std::fmod(t,period);
        const auto i=std::upper_bound(time.begin(),time.end(),phase)-time.begin();
        if(i==0)return flow.front();
        if(std::size_t(i)==time.size())return flow.back();
        return std::lerp(flow[i-1],flow[i],(phase-time[i-1])/(time[i]-time[i-1]));
    }
};
// Test-only mixed-boundary bridge: the original author flow is commanded
// directly at the native inlet; all terminal pressures are solved by Coupler.
class DrivenNetwork final: public Model {
    std::unique_ptr<CoupledNetwork> net_;
    std::shared_ptr<const Inlet> inlet_;
    std::vector<std::size_t> outlets_;
    double input_=0.;
public:
    DrivenNetwork(std::unique_ptr<CoupledNetwork> n,std::shared_ptr<const Inlet> q)
        :net_(std::move(n)),inlet_(std::move(q)){
        std::size_t in=0;
        for(const auto& p:net_->ports())if(p.end==End::inlet)++in;else outlets_.push_back(p.node);
        require(in==1&&!outlets_.empty(),"expected one prescribed inlet and native terminal ports");
    }
    std::size_t port_count()const noexcept override{return outlets_.size();}
    std::unique_ptr<Model> clone()const override{
        return std::make_unique<DrivenNetwork>(net_->cloneCommitted(),inlet_);
    }
    const auto& nodes()const{return outlets_;}
    const auto& network()const{return *net_;}
    double inlet_volume()const{return input_;}
    Vector advance(double t,double h,const Vector& pressure)override{
        require(t==net_->time()&&pressure.size()==outlets_.size(),"mixed native clock or port shape");
        if(!(h>0&&h<=.75*net_->maxDt()))throw TrialFailure("registered fixed step exceeds native CFL; no subcycling");
        const double q=inlet_->at(t+.5*h);
        std::vector<PortCommand> commands;
        std::size_t j=0;
        for(const auto& p:net_->ports())commands.push_back({p.node,
            p.end==End::inlet?Control::outflow:Control::pressure,
            p.end==End::inlet?-q:pressure.at(j++)});
        try{
            const auto r=net_->trialStep(h,commands);
            require(r.startTime==t&&r.endTime==t+h&&r.ports.size()==commands.size()
                    &&r.substeps==1,"native single-step contract");
            Vector v;double input=0.;
            for(std::size_t k=0;k<commands.size();++k){
                require(r.ports[k].node==commands[k].node,"native port ordering");
                const double z=-r.ports[k].outwardVolume;
                require(std::isfinite(z),"nonfinite native flux");
                if(net_->ports()[k].end==End::inlet)input=z;else v.push_back(z);
            }
            if(std::abs(input-q*h)>1e-15+1e-9*std::abs(q*h))
                throw TrialFailure("native inlet differs from original prescribed flux");
            net_->commit();input_=input;return v;
        }catch(...){net_->rollback();throw;}
    }
};
struct Load{std::size_t node;double rp,rd,c,pc,pout;};
struct Site{std::string name,vessel;double x;};
Config circuit(const Load& l){
    Config c;c.rk4=false;
    const double e=m3_per_ml/(l.c*pa_per_mmhg);
    c.nodes={reservoir("port",l.pc/pa_per_mmhg),storage("S",l.pc/pa_per_mmhg,e),
             reservoir("fixed",l.pout/pa_per_mmhg)};
    c.branches={edge("Rp","port","S",l.rp*m3_per_ml/pa_per_mmhg),
                edge("Rd","S","fixed",l.rd*m3_per_ml/pa_per_mmhg)};
    return c;
}
double read_positive(const YAML::Node& x,const char* key){
    const double v=x[key].as<double>();require(std::isfinite(v)&&v>0,"nonpositive configuration parameter");return v;
}
const DrivenNetwork& one(const Coupler& c){return dynamic_cast<const DrivenNetwork&>(c.model(0));}
const Cardio0DAdapter& zero(const Coupler& c,std::size_t i){return dynamic_cast<const Cardio0DAdapter&>(c.model(i+1));}
double pc(const Coupler& c,std::size_t i){return zero(c,i).state().p.at(1)*pa_per_mmhg;}
double storage_total(const Coupler& c,const std::vector<Load>& loads){
    double v=0.;for(std::size_t i=0;i<loads.size();++i)v+=loads[i].c*(pc(c,i)-loads[i].pout);return v;
}
int main(int argc,char** argv)try{
    if(argc!=3)throw std::invalid_argument("usage: eon-boileau-coupler CASE.yaml NEW_OUTPUT_DIR");
    const fs::path input=argv[1],root=input.parent_path(),out=argv[2];
    const auto spec=YAML::LoadFile(input.string());
    require(spec["boundary"].as<std::string>()=="rcr","only positive-compliance RCR benchmarks supported");
    const auto config=YAML::LoadFile((root/"network.yaml").string());
    const double T=read_positive(config["solver"],"Period");
    const auto cycles=spec["cycles"].as<std::size_t>(),samples=spec["samples_per_cycle"].as<std::size_t>();
    const auto steps=spec["coupling_steps_per_cycle"].as<std::size_t>();
    require(cycles>=3&&cycles<=200&&samples>=20&&steps>=samples&&steps%samples==0
            &&steps<=100000&&cycles<=20000000/steps,"invalid fixed-step budget");
    const double nominal=T/steps;
    auto inlet=std::make_shared<Inlet>();inlet->period=T;
    std::ifstream f(root/"inflow.dat");require(bool(f),"missing registered inflow");
    double t,q;
    while(f>>t>>q){
        require(std::isfinite(t)&&std::isfinite(q)&&(inlet->time.empty()||t>inlet->time.back()),"invalid inlet waveform");
        inlet->time.push_back(t);inlet->flow.push_back(q);
    }
    require(f.eof()&&inlet->time.size()>=2&&inlet->time.front()==0&&
            std::abs(inlet->time.back()-T)<1e-12&&std::abs(inlet->flow.front()-inlet->flow.back())<1e-12,
            "original inlet must cover one periodic beat");
    std::map<std::size_t,Load> map;
    for(const auto& x:spec["loads"]){
        Load l{x["node"].as<std::size_t>(),read_positive(x,"Rp"),read_positive(x,"Rd"),read_positive(x,"C"),
               x["Pc_initial"].as<double>(),x["Pout"].as<double>()};
        require(std::isfinite(l.pc)&&std::isfinite(l.pout)&&map.emplace(l.node,l).second,"invalid RCR identity");
    }
    auto driven=std::make_unique<DrivenNetwork>(std::make_unique<CoupledNetwork>(config),inlet);
    std::vector<Load> loads;std::vector<Junction> junctions;
    std::vector<std::unique_ptr<Model>> models;
    for(auto node:driven->nodes()){
        loads.push_back(map.at(node));map.erase(node);
        const auto i=loads.size()-1;
        junctions.push_back({"terminal_"+std::to_string(node),{{0,i},{i+1,0}},loads[i].pc});
    }
    require(map.empty(),"unmapped original RCR terminal");
    models.push_back(std::move(driven));
    // With this cap every registered fixed macro interval is one BE update.
    for(const auto& l:loads)models.push_back(std::make_unique<Cardio0DAdapter>(circuit(l),
        std::vector<std::string>{"port"},2*nominal));
    Coupler c(std::move(models),std::move(junctions));
    std::vector<Site> sites;std::set<std::string> names;
    for(const auto& x:spec["sites"]){
        Site z{x["name"].as<std::string>(),x["vessel"].as<std::string>(),x["location_m"].as<double>()};
        require(!z.name.empty()&&z.name.find_first_of(",\r\n")==std::string::npos&&std::isfinite(z.x)
                &&names.insert(z.name).second,"invalid registered observation");sites.push_back(z);
    }
    require(!sites.empty()&&fs::create_directory(out),"new output directory required");
    for(const auto& n:{"case.yaml","network.yaml","inflow.dat"})fs::copy_file(root/n,out/n);
    std::ofstream wave(out/"waveforms.csv"),raw(out/"coupling_windows.csv"),mesh(out/"mesh.csv");
    for(auto* s:{&wave,&raw,&mesh}){require(bool(*s),"evidence output");s->imbue(std::locale::classic());*s<<std::setprecision(17);}
    wave<<"cycle,phase_s,t_s,volume_1d,load_storage,cumulative_in,cumulative_distal";
    for(const auto& s:sites)wave<<','<<s.name<<"_P,"<<s.name<<"_Q,"<<s.name<<"_A";
    for(auto l:loads)wave<<",pc_"<<l.node;wave<<'\n';
    raw<<"cycle,window,t0_s,t1_s,cfl_dt_s,requested_in_m3,actual_in_m3,v1_before_m3,v1_after_m3";
    for(const auto& l:loads)for(const auto n:{"pressure_pa","pc_before_pa","pc_after_pa","v0_delta_m3","external_m3","q0_m3","q1_m3"})
        raw<<','<<n<<'_'<<l.node;
    raw<<'\n';mesh<<"vessel,cell,x_m\n";
    for(const auto& v:one(c).network().committedFields()){
        require(v.area.size()==v.positionM.size()&&v.area.size()==v.staticPressurePa.size(),"elastic native coordinate field required");
        for(std::size_t j=0;j<v.area.size();++j)mesh<<v.label<<','<<j<<','<<v.positionM[j]<<'\n';
    }
    mesh.close();require(bool(mesh),"mesh write failure");
    long double vin=0.,vout=0.;
    auto sample=[&](std::size_t cycle,double phase){
        wave<<cycle<<','<<phase<<','<<c.time_s()<<','<<one(c).network().volume()<<','<<storage_total(c,loads)
            <<','<<double(vin)<<','<<double(vout);
        const auto fields=one(c).network().committedFields();
        for(const auto& s:sites){
            const auto v=std::find_if(fields.begin(),fields.end(),[&](const auto& f){return f.label==s.vessel;});
            require(v!=fields.end()&&v->positionM.size()>=2&&v->staticPressurePa.size()==v->positionM.size()
                    &&v->positionM.front()<=s.x&&s.x<=v->positionM.back(),"native site outside cell-centre support");
            const auto j=std::lower_bound(v->positionM.begin(),v->positionM.end(),s.x)-v->positionM.begin();
            auto at=[&](const Vector& a){if(v->positionM[j]==s.x)return a[j];
                return std::lerp(a[j-1],a[j],(s.x-v->positionM[j-1])/(v->positionM[j]-v->positionM[j-1]));};
            wave<<','<<at(v->staticPressurePa)<<','<<at(v->flow)<<','<<at(v->area);
        }
        for(std::size_t i=0;i<loads.size();++i)wave<<','<<pc(c,i);
        wave<<'\n';
    };
    Options o;o.abs_flow_tol=1e-14;o.rel_flow_tol=1e-10;o.flow_scale_m3_s=1e-5;
    o.max_iterations=40;
    for(std::size_t b=0;b<cycles;++b){
        sample(b+1,0.);
        for(std::size_t k=1;k<=steps;++k){
            const double old=c.time_s(),target=T*(double(b)+double(k)/steps),h=target-old;
            const double old_v=one(c).network().volume(),cfl=one(c).network().maxDt();
            Vector old_pc,old_s,old_ext;
            for(std::size_t i=0;i<loads.size();++i){
                old_pc.push_back(pc(c,i));old_s.push_back(zero(c,i).storage_change_m3());
                old_ext.push_back(zero(c,i).other_external_inward_m3());
            }
            auto r=c.step(h,o);
            require(r.end_s==target&&c.time_s()==target&&one(c).network().time()==target,"registered clock changed");
            const double input_v=one(c).inlet_volume();
            vin+=input_v;
            raw<<b+1<<','<<k<<','<<old<<','<<target<<','<<cfl<<','<<inlet->at(old+.5*h)*h
                <<','<<input_v<<','<<old_v<<','<<one(c).network().volume();
            for(std::size_t i=0;i<loads.size();++i){
                const auto& z=zero(c,i);z.validate_checkpoint_time(target);
                const double ext=z.other_external_inward_m3()-old_ext[i];
                vout-=ext;
                raw<<','<<r.pressure_pa.at(i)<<','<<old_pc[i]<<','<<pc(c,i)<<','
                   <<z.storage_change_m3()-old_s[i]<<','<<ext<<','<<r.inward_volume_m3.at(i+1).at(0)
                   <<','<<r.inward_volume_m3.at(0).at(i);
            }
            raw<<'\n';
            if(k%(steps/samples)==0)sample(b+1,T*(double(k)/steps));
        }
        require(bool(raw)&&bool(wave),"native evidence write failure");
        std::cout<<"completed beat "<<b+1<<'/'<<cycles<<std::endl;
    }
    raw.close();wave.close();require(bool(raw)&&bool(wave),"native evidence close failure");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
