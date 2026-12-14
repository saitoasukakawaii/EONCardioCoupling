#include <sstream>
#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <numeric>
#include <iostream>
#include <iomanip>
#include <algorithm>

using namespace eon::cardio::coupling;
namespace li=eon::cardio::coupling::linearization;
using Net=eon::cardio1d::CoupledNetwork;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
void near(double a,double b,double abs,double rel,const char* msg){
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>abs+rel*std::max(std::abs(a),std::abs(b)))
        throw std::runtime_error(std::string(msg)+": "+std::to_string(a)+" vs "+std::to_string(b));
}
auto tube(bool visco){
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1., Ccfl: 0.5, couplingElasticViscoPorts: true}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    if(visco)c["network"][0]["phi_visco"]=100.;
    return std::make_unique<Net>(c);
}
eon::cardio::Config circuit(){
    using namespace eon::cardio;
    Config c;
    auto reservoir=[](std::string name,double p){Node n;n.name=std::move(name);n.activation=Activation::pressure;n.pext=p/pa_per_mmhg;return n;};
    Node storage;storage.name="S";storage.ep=.5;storage.s=.01;storage.v0=20.;
    storage.vinit=storage.v0+10000./pa_per_mmhg/storage.ep;
    c.nodes={reservoir("A",10030.),storage,reservoir("B",9990.),reservoir("fixed",10020.)};
    auto edge=[](std::string name,std::string from,std::string to,double r,double l){
        Branch b;b.name=std::move(name);b.from=std::move(from);b.to=std::move(to);b.r=r;b.l=l;return b;
    };
    c.branches={edge("a","A","S",.5,.001),edge("b","S","B",.7,.002),edge("s","fixed","S",2.,0.)};
    return c;
}
void actions(bool visco){
    Cardio1DAdapter a(tube(visco),.8,10000);
    for(int k=0;k<8;++k)a.advance(a.network().time(),.15*a.network().maxDt(),{10030.,9990.});
    const double t=a.network().time(),h=1.1*a.network().maxDt();
    const auto before=a.checkpoint();const auto init=a.field_initial(t,h);
    require(init.state.size()>4&&init.state.size()%4==0,"fixed FV expanded field layout");
    auto x=init.state;Vector z(x.size());
    for(std::size_t i=0;i<x.size();++i){
        x[i]+=.0001*init.variable_scale[i]*std::sin(double(i+1));
        z[i]=.02*init.variable_scale[i]*std::cos(double(i+1));
    }
    PressureWaveform w{{10030.,9990.},{10035.,9988.},Waveform::linear};
    const auto d=a.field_linearization(t,h,x,w);
    const auto az=d.A(z),cz=d.C(z);const double eps=1e-4;
    auto plus=x,minus=x;
    for(std::size_t i=0;i<x.size();++i){plus[i]+=eps*z[i];minus[i]-=eps*z[i];}
    auto dp=a.field_linearization(t,h,plus,w),dm=a.field_linearization(t,h,minus,w);
    for(std::size_t i=0;i<x.size();++i)
        near(az[i],(dp.residual[i]-dm.residual[i])/(2*eps),1e-12,2e-4,"fixed FV A direction");
    for(std::size_t i=0;i<2;++i)
        near(cz[i],(dp.volume[i]-dm.volume[i])/(2*eps),1e-16,2e-4,"fixed FV C direction");
    Vector p{2.,-3.};auto wp=w,wm=w;
    for(std::size_t i=0;i<2;++i){wp.end_pa[i]+=eps*p[i];wm.end_pa[i]-=eps*p[i];}
    dp=a.field_linearization(t,h,x,wp);dm=a.field_linearization(t,h,x,wm);
    const auto bz=d.B(p),dz=d.D(p);
    for(std::size_t i=0;i<x.size();++i)
        near(bz[i],(dp.residual[i]-dm.residual[i])/(2*eps),1e-12,2e-4,"fixed FV B direction");
    for(std::size_t i=0;i<2;++i)
        near(dz[i],(dp.volume[i]-dm.volume[i])/(2*eps),1e-16,2e-4,"fixed FV D direction");
    const auto inverse=d.solve_A(az);
    for(std::size_t i=0;i<x.size();++i)near(inverse[i],z[i],1e-13,1e-8,"fixed FV chronological PC");
    bool rejected=false;try{a.accept_field(t,h,x,w);}catch(const TrialFailure&){rejected=true;}
    require(rejected&&a.checkpoint()==before,"unconverged arbitrary FV acceptance rollback");
}
void coupled(bool visco,bool active=false,bool nonlinear=false){
    auto a=std::make_unique<Cardio1DAdapter>(tube(visco),.8,10000);
    auto cfg=circuit();
    if(active){
        // Smooth active chamber, cosine pulse wraps the period boundary.
        // Warm and coupled paths both use native physical time.
        auto& s=cfg.nodes[1];
        s.activation=eon::cardio::Activation::cosine;s.ea=.02;s.start=.76;s.rise=.1;s.fall=.1;
    }
    if(nonlinear){
        cfg.branches[0].valve=true;cfg.branches[0].k=.03;
        cfg.branches[1].k=.02;
    }
    auto b=std::make_unique<Cardio0DAdapter>(cfg,std::vector<std::string>{"A","B"},.001);
    Vector p{10030.,9990.};
    for(int k=0;k<8;++k){
        const double t=a->network().time(),h=.15*a->network().maxDt();
        a->advance(t,h,p);b->advance(t,h,p);
    }
    const double t0=a->network().time();
    std::vector<std::unique_ptr<Model>> models;models.push_back(std::move(b));models.push_back(std::move(a));
    FullFieldCoupler full(std::move(models),{{"A",{{0,0},{1,0}},p[0]},{"B",{{0,1},{1,1}},p[1]}},t0);
    FullFieldOptions o;o.internal_tol=1e-11;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;
    o.flow_scale_m3_s=1e-6;o.linear.relative_tol=1e-10;o.linear.absolute_tol=1e-13;
    auto restart=full.clone();
    double max_area=0.,max_flow=0.,max_exchange=0.;
    for(bool ramp:{false,true,false}){
        const auto& previous=dynamic_cast<const Cardio1DAdapter&>(full.model(1));
        auto independent=previous.network().cloneCommitted();
        auto reference=full.model(0).clone();const auto start_p=full.pressure_pa();
        const double t=full.time_s(),h=(ramp?1.1:.25)*independent->maxDt();
        const double end=t+h;const auto count=previous.field_initial(t,h).state.size()/4;
        const auto inventory0=previous.network().volume();
        o.waveform=ramp?Waveform::linear:Waveform::held;
        const auto report=full.step(h,o);
        require(report.newton_iterations>0&&report.field_state.size()==2&&report.field_state[1].size()==4*count,
                "native 0D-1D full-field unknowns missing");
        require(ramp?count>1:count==1,"fixed grid qualification schedule");
        PressureWaveform w{ramp?start_p:report.pressure_pa,report.pressure_pa,o.waveform};
        const auto ref0=reference->advance_waveform(t,end-t,w);
        // Independent ORIGINAL explicit native step on identical fixed grid,
        // never call the new arbitrary-field shadow or acceptance method.
        Vector ref1(2),work(2);
        for(std::size_t k=0;k<count;++k){
            const double next=k+1==count?end:t+(end-t)*(double(k+1)/count);
            const double start=independent->time(),dt=next-start;
            const double alpha=((start-t)+.5*dt)/(end-t);
            Vector stage=w.end_pa;
            if(ramp)for(std::size_t j=0;j<2;++j)stage[j]=std::lerp(w.start_pa[j],w.end_pa[j],alpha);
            std::vector<eon::cardio1d::PortCommand> commands;
            for(std::size_t j=0;j<2;++j)commands.push_back({independent->ports()[j].node,eon::cardio1d::Control::pressure,stage[j]});
            const auto r=independent->trialStep(dt,commands);independent->commit();
            for(std::size_t j=0;j<2;++j){ref1[j]-=r.ports[j].outwardVolume;work[j]-=r.ports[j].outwardPressureWork;}
            const auto f=independent->committedFields().at(0);
            for(std::size_t i=0;i<2;++i){
                near(report.field_state[1][4*k+i],f.area[i],1e-15,1e-8,"solved intermediate FV area vs native");
                near(report.field_state[1][4*k+2+i],f.flow[i],1e-13,1e-8,"solved intermediate FV flow vs native");
            }
        }
        const auto& accepted=dynamic_cast<const Cardio1DAdapter&>(full.model(1));
        const auto f=accepted.network().committedFields().at(0),g=independent->committedFields().at(0);
        for(std::size_t i=0;i<2;++i){
            require(f.area[i]==report.field_state[1][4*(count-1)+i]&&f.flow[i]==report.field_state[1][4*(count-1)+2+i],
                    "committed physical FV fields were replaced by local advance");
            max_area=std::max(max_area,std::abs(f.area[i]-g.area[i]));
            max_flow=std::max(max_flow,std::abs(f.flow[i]-g.flow[i]));
        }
        for(std::size_t j=0;j<2;++j){
            max_exchange=std::max(max_exchange,std::abs(report.inward_volume_m3[1][j]-ref1[j]));
            near(report.inward_volume_m3[1][j],ref1[j],1e-16,1e-8,"native fixed FV exchange");
            near(report.inward_volume_m3[0][j],ref0[j],1e-15,1e-8,"native BE exchange");
            near(accepted.last_inward_pressure_work_j()[j],work[j],1e-12,1e-8,"native FV work");
        }
        near(accepted.network().volume()-inventory0,std::accumulate(ref1.begin(),ref1.end(),0.),1e-15,1e-8,"native FV mass");
        const auto& zero=dynamic_cast<const Cardio0DAdapter&>(full.model(0));
        const auto& oracle=dynamic_cast<const Cardio0DAdapter&>(*reference);
        for(const auto member:{&eon::cardio::State::p,&eon::cardio::State::v,&eon::cardio::State::q}){
            const auto& x=zero.state().*member;const auto& y=oracle.state().*member;
            for(std::size_t i=0;i<x.size();++i)near(x[i],y[i],1e-8,1e-10,"native BE solved fields");
        }
        Cardio1DAdapter restored(tube(visco),.8,10000);
        restored.restore_checkpoint(accepted.checkpoint());
        require(restored.checkpoint()==accepted.checkpoint(),"solved FV checkpoint integrity");
    }
    // Restore an earlier native configuration to the accepted common time.
    std::stringstream checkpoint;
    full.save_checkpoint(checkpoint);restart.load_checkpoint(checkpoint);
    require(restart.time_s()==full.time_s()&&restart.pressure_pa()==full.pressure_pa(),
            "Native full-field restart outer state");
    for(std::size_t k=0;k<2;++k)
        require(restart.model(k).checkpoint()==full.model(k).checkpoint(),"Native full-field restart domain payload");
    const double h=.25*dynamic_cast<const Cardio1DAdapter&>(full.model(1)).network().maxDt();
    o.waveform=Waveform::linear;
    const auto a_report=full.step(h,o),b_report=restart.step(h,o);
    require(a_report.pressure_pa==b_report.pressure_pa&&a_report.field_state==b_report.field_state&&
            a_report.inward_volume_m3==b_report.inward_volume_m3,"Native full-field restart continuation");
    auto adaptive=full.clone(),manual=full.clone();
    FullFieldAdaptiveOptions adaptive_options;adaptive_options.pressure_abs_pa=1e6;adaptive_options.volume_abs_m3=1.;
    adaptive_options.field_abs_scaled=10.;adaptive_options.field_rel=0.;
    const auto ar=adaptive.step_adaptive(h,h,o,adaptive_options);
    const auto first=manual.step(ar.midpoint_s-manual.time_s(),o);
    const auto second=manual.step(ar.end_s-manual.time_s(),o);
    require(ar.adaptive&&ar.rejected_steps==0&&ar.first_half_field_state==first.field_state&&
            ar.field_state==second.field_state,"Native adaptive half-window layout");
    for(std::size_t k=0;k<2;++k)
        require(adaptive.model(k).checkpoint()==manual.model(k).checkpoint(),"Native adaptive accepted trajectory");
    std::cout<<std::setprecision(17)<<"native full-field 0D-1D "<<(visco?"viscoelastic":"elastic")
        <<(active?" active-elastance":" passive")<<(nonlinear?" inertial-quadratic":" linear")
        <<" max_area_error_m2="<<max_area<<" max_flow_error_m3_s="<<max_flow
        <<" max_exchange_error_m3="<<max_exchange<<'\n';
}
// Native network parity uses the original authoritative explicit update
// on the exact same fixed grid. It exercises a real internal junction.
void network_fields(int material){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5, couplingElasticViscoPorts: true}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.055, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: daughter1, sn: 2, tn: 3, L: 0.085, M: 2, R0: 0.0024, E: 700000, h0: 0.0003, Pd: 10000, outletType: external, phi_visco: 100}
  - {label: daughter2, sn: 2, tn: 4, L: 0.115, M: 2, R0: 0.0021, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)");
    if(material){
        for(std::size_t k=0;k<3;++k){
            auto v=cfg["network"][k];v["Pd"]=60.;
            if(material==1||k!=0){v["vesselType"]="vein";v["Pd"]=0.;v["Pext"]=66.661;v["Pinit"]=60.;}
        }
        if(material==2)cfg["network"][1]["R_proximal"]=1e6;
    }
    const double base=material?60.:10000.,scale=material?.001:1.;
    const Vector p{base+90.*scale,base-20.*scale,base-30.*scale};
    Cardio1DAdapter a(std::make_unique<Net>(cfg),.8,10000);
    for(int k=0;k<(material?32:16);++k)
        a.advance(a.network().time(),.25*a.network().maxDt(),p);
    const auto before=a.checkpoint();
    const double t=a.network().time(),h=.75*a.network().maxDt(),end=t+h;
    const auto init=a.field_initial(t,h);
    const auto count=init.state.size()/12;
    require(count>1&&init.state.size()==12*count,"Native network full-field layout");
    Vector p1=p;p1[0]+=10.*scale;p1[1]-=5.*scale;p1[2]-=5.*scale;
    PressureWaveform w{p,p1,Waveform::linear};
    auto oracle=a.network().cloneCommitted();Vector x,volume(3);
    const auto inventory=oracle->volume();
    for(std::size_t k=0;k<count;++k){
        const double next=k+1==count?end:t+(end-t)*(double(k+1)/count);
        const double start=oracle->time(),dt=next-start;
        const double alpha=((start-t)+.5*dt)/(end-t);
        std::vector<eon::cardio1d::PortCommand> commands;
        for(std::size_t j=0;j<3;++j)commands.push_back({oracle->ports()[j].node,eon::cardio1d::Control::pressure,std::lerp(p[j],p1[j],alpha)});
        const auto r=oracle->trialStep(dt,commands);oracle->commit();
        for(std::size_t j=0;j<3;++j)volume[j]-=r.ports[j].outwardVolume;
        const auto f=oracle->committedFields();
        for(const auto& v:f)x.insert(x.end(),v.area.begin(),v.area.end());
        for(const auto& v:f)x.insert(x.end(),v.flow.begin(),v.flow.end());
    }
    auto d=a.field_linearization(t,h,x,w);
    for(std::size_t i=0;i<x.size();++i)
        near(d.residual[i],0.,1e-12,0.,"Native network candidate residual");
    for(std::size_t j=0;j<3;++j)near(d.volume[j],volume[j],1e-16,1e-8,"Native network exchange");
    // Independent centered off-solution directional checks in field and
    // pressure spaces; both directions enter the shared junction root.
    Vector dx(x.size());for(std::size_t i=0;i<x.size();++i)
        dx[i]=.001*init.variable_scale[i]*std::sin(double(i+1));
    const double eps=1e-4;
    auto xp=x,xm=x;
    for(std::size_t i=0;i<x.size();++i){xp[i]+=eps*dx[i];xm[i]-=eps*dx[i];}
    auto hi=a.field_linearization(t,h,xp,w),lo=a.field_linearization(t,h,xm,w);
    const auto az=d.A(dx),cz=d.C(dx);
    for(std::size_t i=0;i<x.size();++i)near(az[i],(hi.residual[i]-lo.residual[i])/(2*eps),1e-11,2e-3,"Network A");
    for(std::size_t i=0;i<3;++i)near(cz[i],(hi.volume[i]-lo.volume[i])/(2*eps),1e-15,2e-3,"Network C");
    Vector dp{2.*scale,-3.*scale,1.*scale};auto wp=w,wm=w;
    for(std::size_t i=0;i<3;++i){wp.end_pa[i]+=eps*dp[i];wm.end_pa[i]-=eps*dp[i];}
    hi=a.field_linearization(t,h,x,wp);lo=a.field_linearization(t,h,x,wm);
    const auto bz=d.B(dp),dz=d.D(dp);
    for(std::size_t i=0;i<x.size();++i)near(bz[i],(hi.residual[i]-lo.residual[i])/(2*eps),1e-11,2e-3,"Network B");
    for(std::size_t i=0;i<3;++i)near(dz[i],(hi.volume[i]-lo.volume[i])/(2*eps),1e-15,2e-3,"Network D");
    require(a.checkpoint()==before,"Network residual/action modified accepted state");
    const auto inverse=d.solve_A(az);
    for(std::size_t i=0;i<x.size();++i)near(inverse[i],dx[i],1e-13,1e-7,"Network chronological inverse");
    const auto v=a.accept_field(t,h,x,w);
    require(a.network().time()==end,"Network acceptance clock");
    for(std::size_t j=0;j<3;++j)near(v[j],volume[j],1e-16,1e-8,"Accepted network exchange");
    near(a.network().volume()-inventory,std::accumulate(v.begin(),v.end(),0.),1e-15,1e-8,"Network total mass");
    auto f=a.network().committedFields(),g=oracle->committedFields();
    for(std::size_t k=0;k<f.size();++k){
        require(f[k].area==g[k].area&&f[k].flow==g[k].flow&&f[k].previousArea==g[k].previousArea,
                "Network accepted cells or viscoelastic history differ");
    }
    std::cout<<"Native network full-field material "<<material<<", "<<count<<" fixed substeps\n";
}
// Same physical predecessor and single-FV-step grid for both independent
// reduced native trials and simultaneous full-field Newton. The 0D uses
// multiple BE substeps. Two drives force opposite ideal valve regimes.
void coupled_ideal_diode(bool open){
    using namespace eon::cardio;
    Config cfg;
    Node a;a.name="A";a.activation=Activation::pressure;a.pext=10000./pa_per_mmhg;
    Node b;b.name="B";b.activation=Activation::pressure;b.pext=10000./pa_per_mmhg;
    Node s;s.name="S";s.ep=.05;s.v0=20.;s.vinit=s.v0+(open?9960.:10040.)/pa_per_mmhg/s.ep;
    cfg.nodes={a,s,b};
    Branch d;d.name="valve";d.from="A";d.to="S";d.r=.5;d.valve=true;
    Branch r;r.name="return";r.from="S";r.to="B";r.r=.7;
    cfg.branches={d,r};
    auto net=tube(false);const double zero_h=.07*net->maxDt();
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(cfg,std::vector<std::string>{"A","B"},zero_h));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    std::vector<Junction> joints{{"A",{{0,0},{1,0}},10000.},{"B",{{0,1},{1,1}},10000.}};
    Coupler ref(std::move(m),joints);
    Options ro;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-6;
    for(int k=0;k<8;++k)
        ref.step(.12*dynamic_cast<const Cardio1DAdapter&>(ref.model(1)).network().maxDt(),ro);
    for(std::size_t j=0;j<2;++j)joints[j].initial_pressure_pa=ref.pressure_pa()[j];
    std::vector<std::unique_ptr<Model>> copy;for(std::size_t j=0;j<2;++j)copy.push_back(ref.model(j).clone());
    FullFieldCoupler full(std::move(copy),joints,ref.time_s());
    FullFieldOptions fo;fo.internal_tol=1e-11;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    auto inventory=[](const auto& c){
        const auto& z=dynamic_cast<const Cardio0DAdapter&>(c.model(0));
        const auto& a=dynamic_cast<const Cardio1DAdapter&>(c.model(1));
        return m3_per_ml*std::accumulate(z.state().v.begin(),z.state().v.end(),0.)+a.network().volume();
    };
    const double initial=inventory(full);
    for(int k=0;k<4;++k){
        const double h=.2*dynamic_cast<const Cardio1DAdapter&>(ref.model(1)).network().maxDt();
        fo.waveform=ro.waveform=k%2?Waveform::linear:Waveform::held;
        const auto a=full.step(h,fo);const auto b=ref.step(h,ro);
        const auto& z=dynamic_cast<const Cardio0DAdapter&>(full.model(0));
        const auto& rz=dynamic_cast<const Cardio0DAdapter&>(ref.model(0));
        const auto& v=dynamic_cast<const Cardio1DAdapter&>(full.model(1));
        const auto& rv=dynamic_cast<const Cardio1DAdapter&>(ref.model(1));
        require(a.field_state.at(0).size()>8&&v.last_native_substeps()==1&&rv.last_native_substeps()==1,"diode matched grid");
        require(z.state().q[0]>=0.&&(open?z.state().q[0]>1e-6:z.state().q[0]==0.),"expected ideal valve regime");
        near(z.state().q[0],std::max(0.,z.state().p[0]-z.state().p[1])/d.r,1e-8,1e-9,"diode law");
        for(const auto member:{&State::p,&State::v,&State::q})
            for(std::size_t i=0;i<(z.state().*member).size();++i)
                near((z.state().*member)[i],(rz.state().*member)[i],1e-7,1e-8,"diode reduced/full native state parity");
        for(std::size_t j=0;j<2;++j){
            near(a.pressure_pa[j],b.pressure_pa[j],1e-3,1e-8,"diode reduced/full interface pressure");
            for(std::size_t i=0;i<2;++i)
                near(a.inward_volume_m3[i][j],b.inward_volume_m3[i][j],2e-15,1e-7,"diode reduced/full exchange");
            near(a.inward_volume_m3[0][j]+a.inward_volume_m3[1][j],0.,1e-15,0.,"diode junction mass balance");
        }
        const auto vf=v.network().committedFields(),rf=rv.network().committedFields();
        require(vf.size()==1&&rf.size()==1,"diode tube fields");
        for(std::size_t i=0;i<vf[0].area.size();++i){
            near(vf[0].area[i],rf[0].area[i],1e-12,1e-8,"diode native area parity");
            near(vf[0].flow[i],rf[0].flow[i],1e-10,1e-7,"diode native flow parity");
        }
        near(inventory(full),initial,2e-13,0.,"diode closed inventory");
        require(v.network().time()==full.time_s()&&rv.network().time()==ref.time_s(),"diode synchronized clocks");
    }
    std::cout<<"Native 0D-1D ideal diode "<<(open?"conducting":"closed")<<" reduced/full parity passed\n";
}
int main()try{
    actions(false);actions(true);coupled(false);coupled(true);coupled(false,true);coupled(false,false,true);
    coupled_ideal_diode(true);coupled_ideal_diode(false);
    network_fields(0);network_fields(1);network_fields(2);
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
