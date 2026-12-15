#include "../native_fixture.hpp"
// New inertial/nonlinear cases; the qualified ideal-valve fixture is unchanged.
#include <array>
#include <locale>
#include <sstream>

using namespace native_fixture;
namespace {
constexpr std::size_t cells=4;
constexpr double start=.8,period=.8,max_h=.0008,zero_h=.001;
const Cardio0DAdapter& zero(const auto& c,std::size_t i){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(i));
}
const Cardio1DAdapter& one(const auto& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(1));
}
std::vector<Junction> joints(const Vector& p){
    require(p.size()==4,"beat junction shape");
    return {{"aorta",{{0,0},{1,0}},p[0]},
        {"distal_artery",{{1,1},{2,0}},p[1]},
        {"proximal_vein",{{2,1},{1,2}},p[2]},
        {"venous_return",{{1,3},{0,1}},p[3]}};
}
std::vector<std::unique_ptr<Model>> copy_models(const auto& c){
    std::vector<std::unique_ptr<Model>> m;
    for(std::size_t i=0;i<3;++i)m.push_back(c.model(i).clone());
    return m;
}
Coupler make(bool quadratic){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 4, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 4, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)");
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(cfg);
    require(net->ports().size()==4,"beat native port count");
    for(std::size_t j=0;j<4;++j)require(net->ports()[j].node==j+1,"beat native port order");
    std::vector<std::unique_ptr<Model>> m;
    auto h=heart();
    for(std::size_t j=0;j<4;++j){h.branches[j].l=.001;h.branches[j].k=quadratic?.0002:0.;}
    if(quadratic)for(std::size_t j=4;j<h.branches.size();++j)h.branches[j].k=.0001;
    auto b=bed();if(quadratic)for(auto& e:b.branches)e.k=.0001;
    m.push_back(std::make_unique<Cardio0DAdapter>(h,std::vector<std::string>{"Ain","Vout"},zero_h));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    m.push_back(std::make_unique<Cardio0DAdapter>(b,std::vector<std::string>{"Aout","Vin"},zero_h));
    return Coupler(std::move(m),joints({10000.,10000.,1000.,1000.}));
}
std::string checkpoint(const FullFieldCoupler& c){
    std::ostringstream out;c.save_checkpoint(out);return out.str();
}
double interval(double t,double target,double cfl){
    require(std::isfinite(cfl)&&cfl>0.&&target>t,"beat time grid");
    const double limit=std::min(max_h,.4*cfl),remaining=target-t;
    // Avoid a tiny last step by splitting the last two windows evenly.
    const double h=remaining<=limit?remaining:(remaining<=2*limit?.5*remaining:limit);
    require(t+h>t&&t+h<=target,"unrepresentable beat step");
    return h;
}
void values(std::ostream& o,const Vector& v,std::size_t n){
    require(v.size()==n,"beat raw vector shape");
    for(double x:v){require(std::isfinite(x),"nonfinite beat sample");o<<','<<x;}
}
void scalar(std::ostream& o,double x){
    require(std::isfinite(x),"nonfinite beat scalar");o<<','<<x;
}
void head(std::ostream& o,const char* prefix){
    auto add=[&](const char* name,std::size_t n){
        for(std::size_t j=0;j<n;++j)o<<','<<prefix<<name<<j;
    };
    add("p_",4);add("q_",8);add("work_",4);
    add("hp_",8);add("hv_",8);add("hq_",7);
    add("bp_",4);add("bv_",4);add("bq_",3);
    add("a_",2*cells);add("f_",2*cells);
    for(auto s:{"native_volume","heart_external","bed_external"})o<<','<<prefix<<s;
}
void snapshot(std::ostream& o,const auto& c,const std::vector<Vector>& q,const Vector& work){
    values(o,c.pressure_pa(),4);require(q.size()==3,"beat exchange domains");
    values(o,q[0],2);values(o,q[1],4);values(o,q[2],2);values(o,work,4);
    const auto& h=zero(c,0).state();const auto& b=zero(c,2).state();
    values(o,h.p,8);values(o,h.v,8);values(o,h.q,7);
    values(o,b.p,4);values(o,b.v,4);values(o,b.q,3);
    const auto f=one(c).network().committedFields();
    require(f.size()==2&&f[0].label=="artery"&&f[1].label=="vein","beat vessel order");
    for(const auto& v:f)values(o,v.area,cells);
    for(const auto& v:f)values(o,v.flow,cells);
    scalar(o,one(c).network().volume());
    scalar(o,zero(c,0).other_external_inward_m3());
    scalar(o,zero(c,2).other_external_inward_m3());
}
void verify_committed(const FullFieldCoupler& full,const FullFieldReport& r){
    require(r.field_state.size()==3,"beat full-field domain count");
    for(std::size_t k:{0u,2u}){
        const auto& s=zero(full,k).state();const auto& x=r.field_state[k];
        const auto n=s.p.size(),m=s.q.size();
        require(s.v.size()==n&&x.size()==2*n+m,"beat one native BE substep");
        for(std::size_t j=0;j<n;++j)
            require(s.p[j]==x[j]&&s.v[j]==x[n+j],"beat committed solved p/v");
        for(std::size_t j=0;j<m;++j)
            require(std::abs(s.q[j]-x[2*n+j])<=1e-9,"beat committed solved flow");
    }
    const auto f=one(full).network().committedFields();const auto& x=r.field_state[1];
    require(f.size()==2&&x.size()==4*cells,"beat one native FV substep");
    for(std::size_t v=0;v<2;++v){
        require(f[v].area.size()==cells&&f[v].flow.size()==cells,"beat FV shape");
        for(std::size_t j=0;j<cells;++j){
            const auto i=v*cells+j;
            require(f[v].area[j]==x[i]&&f[v].flow[j]==x[2*cells+i],"beat committed solved FV");
        }
    }
}
}
int main(int argc,char** argv)try{
    if(argc!=3)throw std::invalid_argument("usage: native_inertial_multibeat inertial|quadratic beat.csv");
    const std::string mode(argv[1]);require(mode=="inertial"||mode=="quadratic","invalid registered case");
    const bool quadratic=mode=="quadratic";const std::size_t beats=quadratic?5:1;
    const double finish=start+period*double(beats),middle=start+period*(double(beats)-.5);
    std::ofstream out(argv[2]);require(bool(out),"beat evidence open");
    out.imbue(std::locale::classic());out<<std::setprecision(17);
    out<<"k,t0,t1,maxdt_full,maxdt_reduced,newton,internal,restart";
    head(out,"full_");head(out,"reduced_");out<<'\n';
    auto reduced=make(quadratic);
    Options ro;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    ro.waveform=Waveform::held;
    FullFieldOptions fo;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;
    fo.waveform=Waveform::held;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    std::size_t warm=0;
    while(reduced.time_s()<start){
        const double h=interval(reduced.time_s(),start,one(reduced).network().maxDt());
        const auto r=reduced.step_with_retry(h,std::min(h,1e-9),ro,18);
        require(r.end_s<=start&&++warm<20000,"beat reduced warmup bound");
    }
    require(reduced.time_s()==start,"beat initial phase");
    FullFieldCoupler full(copy_models(reduced),joints(reduced.pressure_pa()),start);
    auto fresh=make(quadratic);
    FullFieldCoupler restored(copy_models(fresh),joints(fresh.pressure_pa()));
    const std::vector<Vector> no_exchange{Vector(2),Vector(4),Vector(2)};
    out<<0<<','<<start<<','<<start<<','<<one(full).network().maxDt()<<','
       <<one(reduced).network().maxDt()<<",0,0,0";
    snapshot(out,full,no_exchange,Vector(4));snapshot(out,reduced,no_exchange,Vector(4));out<<'\n';
    std::size_t k=0,iterations=0,restarts=0;
    for(std::size_t beat=1;beat<=beats;++beat){
      const double beat_end=start+period*double(beat);
      while(full.time_s()<beat_end){
        const double t=full.time_s();
        require(reduced.time_s()==t,"beat independent reference clock");
        const double df=one(full).network().maxDt(),dr=one(reduced).network().maxDt();
        const double target=t<middle&&middle<beat_end?middle:beat_end;
        const double h=interval(t,target,std::min(df,dr)),end=t+h;
        require(++k<20000&&h<zero_h&&h<.52*std::min(df,dr),"beat matched grid");
        const bool replay=t==middle;
        if(replay){
            ++restarts;
            std::istringstream in(checkpoint(full));restored.load_checkpoint(in);
            require(checkpoint(restored)==checkpoint(full),"beat restart roundtrip");
        }
        // Two independent continuous trajectories. No local reduced reseeding
        // after the common start, no full-field fallback on failure.
        const auto r=full.step(h,fo);
        const auto rr=reduced.step(h,ro);
        require(full.time_s()==end&&reduced.time_s()==end&&r.end_s==end&&rr.end_s==end,
            "beat common endpoint");
        for(std::size_t i=0;i<3;++i){
            full.model(i).validate_checkpoint_time(end);reduced.model(i).validate_checkpoint_time(end);
        }
        require(one(full).last_native_substeps()==1&&one(reduced).last_native_substeps()==1,
            "beat exact matched native FV schedule");
        require(r.max_scaled_internal_residual<=fo.internal_tol,"beat nonlinear convergence");
        verify_committed(full,r);iterations+=r.newton_iterations;
        if(replay){
            const auto again=restored.step(h,fo);
            require(again.pressure_pa==r.pressure_pa&&again.field_state==r.field_state&&
                again.inward_volume_m3==r.inward_volume_m3&&checkpoint(restored)==checkpoint(full),
                "beat exact checkpoint continuation");
        }
        out<<k<<','<<t<<','<<end<<','<<df<<','<<dr<<','<<r.newton_iterations<<','
           <<r.max_scaled_internal_residual<<','<<int(replay);
        snapshot(out,full,r.inward_volume_m3,one(full).last_inward_pressure_work_j());
        snapshot(out,reduced,rr.inward_volume_m3,one(reduced).last_inward_pressure_work_j());out<<'\n';
      }
      require(full.time_s()==beat_end&&reduced.time_s()==beat_end,"exact beat endpoint");
      out.flush();require(bool(out),"completed beat evidence flush");
      std::cout<<mode<<" completed beat="<<beat<<" windows="<<k<<std::endl;
    }
    require(full.time_s()==finish&&reduced.time_s()==finish&&k>=1000*beats&&iterations>0&&restarts==1,"complete continuous beats");
    out.close();require(bool(out),"beat evidence write");
    std::cout<<"Continuous native "<<mode<<" full/reduced beats: "<<beats<<"; "<<k<<" windows, "<<iterations
        <<" full Newton iterations; reduced preparation="<<warm<<" windows\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
