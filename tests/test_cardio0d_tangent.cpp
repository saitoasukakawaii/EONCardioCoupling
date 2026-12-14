#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <cmath>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <numeric>
using namespace eon::cardio;
using namespace eon::cardio::coupling;
namespace li=eon::cardio::coupling::linearization;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
void near(double a,double b,double abs,double rel,const char* msg){
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>abs+rel*std::max(std::abs(a),std::abs(b)))
        throw std::runtime_error(std::string(msg)+": "+std::to_string(a)+" vs "+std::to_string(b));
}
Config circuit(double initial=80.){
    Config c;
    auto reservoir=[](std::string name,double pressure){
        Node n;n.name=std::move(name);n.activation=Activation::pressure;n.pext=pressure;return n;
    };
    auto storage=[](std::string name,double pressure,double e,double visc){
        Node n;n.name=std::move(name);n.ep=e;n.s=visc;n.v0=5.;n.vinit=n.v0+pressure/e;return n;
    };
    Node j;j.name="J";j.activation=Activation::junction;j.qsource=.05;
    c.nodes={reservoir("A",90.),storage("S",initial,.3,.03),j,
             storage("T",65.,.5,.01),reservoir("B",70.),reservoir("fixed",60.)};
    auto branch=[](std::string name,std::string a,std::string b,double R,double L=0.){
        Branch x;x.name=std::move(name);x.from=std::move(a);x.to=std::move(b);x.r=R;x.l=L;return x;
    };
    c.branches={branch("proximal","A","S",.15,.002),branch("middle","S","J",.7),
                branch("distal","J","B",.8),branch("side","J","T",1.2),
                branch("fixed_return","T","fixed",4.),branch("inertial_bypass","T","B",.3,.001)};
    return c;
}
void finite_difference(const Cardio0DAdapter& a,double time,double h,const PressureWaveform& wave){
    const auto checkpoint=a.checkpoint();
    const auto J=a.volume_jacobian(time,h,wave);
    require(J.size()==2&&J[0].size()==2&&std::abs(J[0][1])>1e-14&&std::abs(J[1][0])>1e-14,
            "analytic multiport response must include cross derivatives");
    double max_error=0.;
    constexpr double delta=.25;
    for(std::size_t j=0;j<2;++j){
        auto p=wave,m=wave;p.end_pa[j]+=delta;m.end_pa[j]-=delta;
        if(wave.kind==Waveform::held){p.start_pa=p.end_pa;m.start_pa=m.end_pa;}
        auto plus=a.clone(),minus=a.clone();
        const auto vp=plus->advance_waveform(time,h,p),vm=minus->advance_waveform(time,h,m);
        for(std::size_t i=0;i<2;++i){
            const double fd=(vp[i]-vm[i])/(2*delta);
            max_error=std::max(max_error,std::abs(J[i][j]-fd));
            near(J[i][j],fd,2e-17,2e-6,"exact macro-volume sensitivity");
        }
    }
    require(a.checkpoint()==checkpoint,"pure sensitivity mutated native state");
    std::cout<<std::setprecision(17)<<"native BE "<<(wave.kind==Waveform::held?"held":"ramp")
        <<" h="<<h<<" max_abs_J_error_m3_per_Pa="<<max_error<<'\n';
}
void residual_and_monolithic(){
    Cardio0DAdapter a(circuit(),{"A","B"},.002),b(circuit(76.),{"A","B"},.002);
    const double h=.002;const Vector p{12000.,9000.},pb{p[1],p[0]};
    Vector x=a.state().p,y=b.state().p;
    x[1]+=.2;y[3]-=.1;
    auto aa=a.linearize_be(0.,h,x,p),bb=b.linearize_be(0.,h,y,pb);
    constexpr double e=1e-3;
    // Independent centered differentiation of the actual residual API.
    for(std::size_t k=0;k<x.size();++k){
        auto xp=x,xm=x;xp[k]+=e;xm[k]-=e;
        const auto plus=a.linearize_be(0.,h,xp,p),minus=a.linearize_be(0.,h,xm,p);
        for(std::size_t i=0;i<x.size();++i)near(aa.A[i][k],(plus.residual[i]-minus.residual[i])/(2*e),1e-8,1e-7,"native F_x");
        for(std::size_t i=0;i<2;++i)near(aa.C[i][k],(plus.volume[i]-minus.volume[i])/(2*e),1e-16,1e-7,"native V_x");
    }
    for(std::size_t k=0;k<2;++k){
        auto pp=p,pm=p;pp[k]+=e;pm[k]-=e;
        const auto plus=a.linearize_be(0.,h,x,pp),minus=a.linearize_be(0.,h,x,pm);
        for(std::size_t i=0;i<x.size();++i)near(aa.B[i][k],(plus.residual[i]-minus.residual[i])/(2*e),1e-10,1e-7,"native F_p");
        for(std::size_t i=0;i<2;++i)near(aa.D[i][k],(plus.volume[i]-minus.volume[i])/(2*e),1e-16,1e-7,"native V_p");
    }
    const auto delta=li::solve_condensed({aa,bb},{{0,1},{1,0}},2);
    Vector pressure=p;
    for(std::size_t i=0;i<2;++i)pressure[i]+=delta.pressure_pa[i];
    for(std::size_t i=0;i<x.size();++i){x[i]+=delta.state[0][i];y[i]+=delta.state[1][i];}
    const Vector reverse{pressure[1],pressure[0]};
    const auto ra=a.linearize_be(0.,h,x,pressure),rb=b.linearize_be(0.,h,y,reverse);
    for(auto* z:{&ra,&rb})for(double q:z->residual)near(q,0.,2e-9,0.,"full native BE residual after correction");
    for(std::size_t i=0;i<2;++i)near(ra.volume[i]+rb.volume[1-i],0.,1e-17,0.,"full native port residual after correction");
    auto make=[&](){
        std::vector<std::unique_ptr<Model>> m;m.push_back(a.clone());m.push_back(b.clone());
        return Coupler(std::move(m),{{"A",{{0,0},{1,1}},p[0]},{"B",{{0,1},{1,0}},p[1]}});
    };
    auto exact=make(),fd=make();Options o;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-10;
    auto opts=o;opts.analytic_jacobian=false;
    auto ar=exact.step(h,o),br=fd.step(h,opts);
    for(std::size_t i=0;i<2;++i){
        near(ar.pressure_pa[i],pressure[i],1e-6,1e-10,"condensed full residual vs native trial Newton");
        near(ar.pressure_pa[i],br.pressure_pa[i],1e-6,1e-10,"analytic vs FD native coupling pressure");
        const auto& z=dynamic_cast<const Cardio0DAdapter&>(exact.model(i));
        const auto& expected=i==0?x:y;
        for(std::size_t j=0;j<expected.size();++j)near(z.state().p[j],expected[j],1e-8,1e-10,"recovered native nodal pressure");
        for(std::size_t j=0;j<2;++j)near(ar.inward_volume_m3[i][j],br.inward_volume_m3[i][j],1e-15,1e-8,"native volume parity");
    }
    require(ar.model_trials<br.model_trials,"analytic native tangent did not save model trials");
    std::cout<<"two native 0D domains: analytic model trials="<<ar.model_trials<<", FD model trials="<<br.model_trials<<'\n';
}
void native_full_field(){
    auto make=[](){
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(std::make_unique<Cardio0DAdapter>(circuit(),std::vector<std::string>{"A","B"},.002));
        m.push_back(std::make_unique<Cardio0DAdapter>(circuit(76.),std::vector<std::string>{"A","B"},.002));
        return m;
    };
    const std::vector<Junction> joints{{"A",{{0,0},{1,1}},12000.},{"B",{{0,1},{1,0}},9000.}};
    FullFieldCoupler full(make(),joints);Coupler reference(make(),joints);
    FullFieldOptions o;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-10;o.internal_tol=1e-9;
    Options ref;ref.abs_flow_tol=o.abs_flow_tol;ref.rel_flow_tol=o.rel_flow_tol;
    std::size_t kstep=0;
    for(double h:{.002,.005,.007,.002}){
        const bool ramp=(kstep++%2)==1;
        o.waveform=ref.waveform=ramp?Waveform::linear:Waveform::held;
        const auto a=full.step(h,o);const auto b=reference.step(h,ref);
        const auto count=static_cast<std::size_t>(std::ceil(h/.002-1e-10));
        require(a.newton_iterations>0&&a.field_state.size()==2&&a.field_state[0].size()==18*count&&
            a.max_scaled_internal_residual<=o.internal_tol,"native full-field states not solved");
        for(std::size_t j=0;j<2;++j)near(a.pressure_pa[j],b.pressure_pa[j],1e-6,1e-10,"native full-field pressure parity");
        for(std::size_t k=0;k<2;++k){
            const auto& x=dynamic_cast<const Cardio0DAdapter&>(full.model(k));
            const auto& y=dynamic_cast<const Cardio0DAdapter&>(reference.model(k));
            for(const auto member:{&State::p,&State::v,&State::q}){
                const auto& u=x.state().*member;const auto& v=y.state().*member;
                require(u.size()==v.size(),"native full-field reconstructed state shape");
                for(std::size_t i=0;i<u.size();++i)near(u[i],v[i],1e-8,1e-10,"native full-field reconstructed state");
            }
            for(std::size_t j=0;j<2;++j)near(a.inward_volume_m3[k][j],b.inward_volume_m3[k][j],1e-15,1e-8,"native full-field exchange");
            near(x.storage_change_m3(),y.storage_change_m3(),1e-15,1e-8,"native full-field storage");
            near(x.other_external_inward_m3(),y.other_external_inward_m3(),1e-15,1e-8,"native full-field external supply");
        }
    }
    const auto time=full.time_s();const auto pressure=full.pressure_pa();
    const auto before=full.model(0).checkpoint();bool refused=false;
    try{full.step(1.,o);}catch(const std::invalid_argument&){refused=true;}
    require(refused&&full.time_s()==time&&full.pressure_pa()==pressure&&full.model(0).checkpoint()==before,
            "expanded BE window limit must preserve accepted state");
    std::cout<<"Native two-domain simultaneous multi-substep pressure/volume/branch-flow BE parity passed\n";
}
void expanded_action_audit(){
    Cardio0DAdapter a(circuit(),{"A","B"},.002);
    const double h=.005;const PressureWaveform w{{12000.,9000.},{12100.,8900.},Waveform::linear};
    auto init=a.field_initial(0.,h);auto x=init.state;
    require(x.size()==54,"expanded BE three-substep layout");
    for(std::size_t i=0;i<x.size();++i)x[i]+=.02*std::sin(double(i));
    const auto d=a.field_linearization(0.,h,x,w);Vector z(x.size());
    for(std::size_t i=0;i<z.size();++i)z[i]=.1*std::cos(double(i));
    const auto dz=d.A(z),dv=d.C(z);auto lo=x,hi=x;
    const double eps=1e-3;
    for(std::size_t i=0;i<x.size();++i){lo[i]-=eps*z[i];hi[i]+=eps*z[i];}
    const auto dl=a.field_linearization(0.,h,lo,w),dh=a.field_linearization(0.,h,hi,w);
    for(std::size_t i=0;i<x.size();++i)
        near(dz[i],(dh.residual[i]-dl.residual[i])/(2*eps),1e-7,1e-7,"expanded time-coupled A action");
    for(std::size_t i=0;i<2;++i)
        near(dv[i],(dh.volume[i]-dl.volume[i])/(2*eps),1e-16,1e-7,"expanded C action");
    auto wp=w,wm=w;Vector p{.7,-.9};
    for(std::size_t i=0;i<2;++i){wp.end_pa[i]+=eps*p[i];wm.end_pa[i]-=eps*p[i];}
    const auto pl=a.field_linearization(0.,h,x,wm),ph=a.field_linearization(0.,h,x,wp);
    const auto bp=d.B(p);
    for(std::size_t i=0;i<x.size();++i)
        near(bp[i],(ph.residual[i]-pl.residual[i])/(2*eps),1e-9,1e-7,"expanded waveform B action");
    const auto recovered=d.solve_A(dz);
    for(std::size_t i=0;i<x.size();++i)near(recovered[i],z[i],1e-8,1e-8,"expanded chronological block inverse");
    std::cout<<"Expanded native BE time-coupled block actions and chronological inverse passed\n";
}
// Local imposed-pressure switching oracle: native Network::step on the same
// BE grid, no call to the new residual/acceptance implementation.
void diode_switching(){
    Config cfg;
    Node a;a.name="A";a.activation=Activation::pressure;a.pext=95.;
    Node b;b.name="B";b.activation=Activation::pressure;b.pext=70.;
    Node v;v.name="S";v.ep=.01;v.v0=20.;v.vinit=v.v0+75./v.ep;
    cfg.nodes={a,v,b};
    Branch d;d.name="valve";d.from="A";d.to="S";d.r=.5;d.valve=true;
    Branch r;r.name="drain";r.from="S";r.to="B";r.r=1.;
    cfg.branches={d,r};
    Cardio0DAdapter z(cfg,{"A","B"},.001);
    require(z.supports_full_field_be()&&!z.supports_linear_be(),"ideal diode expanded-only capability");
    require(z.volume_jacobian(0.,.004,{{95.*pa_per_mmhg,70.*pa_per_mmhg},{63.*pa_per_mmhg,70.*pa_per_mmhg},Waveform::linear}).empty(),"diode reduced FD fallback");
    double t=0.;bool saw_open=false,saw_closed=false,saw_open_to_closed=false,saw_closed_to_open=false;
    bool was_open=z.state().q[0]>0.;
    for(const auto ends:{std::pair<double,double>{95.,63.},{63.,95.}}){
        const double h=.004,end=t+h;
        const PressureWaveform w{{ends.first*pa_per_mmhg,70.*pa_per_mmhg},{ends.second*pa_per_mmhg,70.*pa_per_mmhg},Waveform::linear};
        auto oracle=z.state();Vector x,exchange(2);
        const auto before=z.checkpoint();
        for(int k=1;k<=4;++k){
            const double p=(1.-k/4.)*ends.first+(k/4.)*ends.second;
            cfg.nodes[0].pext=p;
            const double t0=t+(end-t)*((k-1)/4.),t1=k==4?end:t+(end-t)*(k/4.);
            oracle=Network(cfg).step(t1,t1-t0,oracle);
            const double dp=oracle.p[0]-oracle.p[1],q=oracle.q[0];
            near(q,std::max(0.,dp)/d.r,1e-10,1e-10,"native ideal diode constitutive law");
            require(q>=0.&&std::abs(dp)>1.,"switching fixture away from kink");
            const bool open=q>0.;
            saw_open|=open;saw_closed|=!open;
            saw_open_to_closed|=was_open&&!open;saw_closed_to_open|=!was_open&&open;was_open=open;
            for(const auto* f:{&oracle.p,&oracle.v,&oracle.q})x.insert(x.end(),f->begin(),f->end());
            exchange[0]+=(t1-t0)*q*m3_per_ml;exchange[1]-=(t1-t0)*oracle.q[1]*m3_per_ml;
        }
        auto action=z.field_linearization(t,h,x,w);
        for(double f:action.residual)near(f,0.,1e-8,0.,"diode expanded native residual");
        Vector direction(x.size());for(std::size_t i=0;i<x.size();++i)direction[i]=.1*std::sin(double(i+1));
        const auto av=action.A(direction),recover=action.solve_A(av);
        auto plus=x,minus=x;
        for(std::size_t i=0;i<x.size();++i){plus[i]+=.001*direction[i];minus[i]-=.001*direction[i];}
        const auto ap=z.field_linearization(t,h,plus,w),am=z.field_linearization(t,h,minus,w);
        for(std::size_t i=0;i<x.size();++i){
            near(av[i],(ap.residual[i]-am.residual[i])/.002,1e-7,1e-6,"diode generalized action off kink");
            near(recover[i],direction[i],1e-8,1e-7,"diode chronological inverse");
        }
        auto bad=x;bad[6]+=.01;bool rejected=false;
        try{z.accept_field(t,h,bad,w);}catch(const TrialFailure&){rejected=true;}
        require(rejected&&z.checkpoint()==before,"diode invalid candidate rollback");
        const auto actual=z.accept_field(t,h,x,w);
        for(std::size_t j=0;j<2;++j)near(actual[j],exchange[j],1e-15,1e-8,"diode accepted exchange");
        for(const auto member:{&State::p,&State::v,&State::q})
            for(std::size_t i=0;i<(oracle.*member).size();++i)
                near((z.state().*member)[i],(oracle.*member)[i],1e-8,1e-10,"diode accepted native state");
        if(!was_open)require(z.state().q[0]==0.,"closed diode exact zero");
        t=end;
    }
    require(saw_open&&saw_closed&&saw_open_to_closed&&saw_closed_to_open,"both ideal valve transitions required");
    auto inertial=cfg;inertial.branches[0].l=.01;
    Cardio0DAdapter unsupported(inertial,{"A","B"},.001);
    require(unsupported.supports_full_field_be()&&!unsupported.supports_linear_be(),"inertial diode expanded-only support");
    std::cout<<"Native ideal diode open/close transitions, action, inverse and transactional acceptance passed\n";
}
// Native prescribed-pressure oracle across a complete beat and across the
// periodic wrap. Independently advance Network::step at each right endpoint;
// do not call the expanded residual, derivative, or acceptance in that oracle.
void active_elastance_beat(bool valve){
    Config cfg;cfg.hr=75.;
    auto port=[](const char* name,double p){Node n;n.name=name;n.activation=Activation::pressure;n.pext=p;return n;};
    auto chamber=[](const char* name,Activation law,double ep,double ea,double volume,double viscosity){
        Node n;n.name=name;n.activation=law;n.ep=ep;n.ea=ea;n.v0=20.;n.vinit=n.v0+volume;n.s=viscosity;return n;
    };
    cfg.nodes={port("A",12.),chamber("LA",Activation::atrium,.15,.12,60.,.008),
        chamber("LV",Activation::ventricle,.12,1.5,85.,.006),
        chamber("C",Activation::cosine,.7,.15,100.,.01),port("B",75.)};
    // Cosine activation crosses the cycle boundary. A nonzero viscosity
    // tests the active storage history terms in the chronological inverse.
    cfg.nodes[3].start=.75;cfg.nodes[3].rise=.10;cfg.nodes[3].fall=.15;
    auto edge=[](const char* name,const char* from,const char* to,double R,bool diode){
        Branch b;b.name=name;b.from=from;b.to=to;b.r=R;b.valve=diode;return b;
    };
    cfg.branches={edge("inlet","A","LA",.2,valve),edge("mitral","LA","LV",.2,valve),
        edge("aortic","LV","C",.3,valve),edge("outlet","C","B",.5,false)};
    constexpr double max_h=.002;
    Cardio0DAdapter z(cfg,{"A","B"},max_h);
    require(z.supports_full_field_be()&&!z.supports_linear_be(),"active expanded-only capability");
    const Vector initial_p{12.*pa_per_mmhg,75.*pa_per_mmhg};
    require(z.volume_jacobian(0.,.004,{initial_p,initial_p,Waveform::held}).empty(),"active reduced FD fallback");
    const double initial_v=std::accumulate(z.state().v.begin(),z.state().v.end(),0.);
    Vector old_p=initial_p,loE(3,1e100),hiE(3,-1e100);
    std::vector<bool> saw_open(3,false),saw_closed(3,false);
    double t=0.,total_exchange=0.;
    constexpr std::size_t n=5,m=4,width=2*n+m,count=2;
    for(std::size_t widx=0;widx<205;++widx){
        const double end=.004*double(widx+1),h=end-t;
        const Vector target{(12.+.5*std::sin(7.*end))*pa_per_mmhg,(75.+.8*std::cos(9.*end))*pa_per_mmhg};
        const bool ramp=widx%2!=0;
        const PressureWaveform w{ramp?old_p:target,target,ramp?Waveform::linear:Waveform::held};
        auto oracle=z.state();Vector x,exchange(2);
        for(std::size_t k=1;k<=count;++k){
            const double a=ramp?double(k)/count:1.;
            for(std::size_t j=0;j<2;++j)cfg.nodes[j?4:0].pext=((1-a)*w.start_pa[j]+a*w.end_pa[j])/pa_per_mmhg;
            const double t0=t+h*(double(k-1)/count),t1=k==count?end:t+h*(double(k)/count);
            const auto previous=oracle;
            oracle=Network(cfg).step(t1,t1-t0,oracle);
            for(std::size_t i=1;i<=3;++i){
                const double dv=oracle.v[i]-previous.v[i];
                const double E=(oracle.p[i]-cfg.nodes[i].pext-cfg.nodes[i].s*dv/(t1-t0))/(oracle.v[i]-cfg.nodes[i].v0);
                require(std::isfinite(E)&&E>0.,"active oracle elastance");
                loE[i-1]=std::min(loE[i-1],E);hiE[i-1]=std::max(hiE[i-1],E);
            }
            if(valve)for(std::size_t j=0;j<3;++j){
                require(oracle.q[j]>=0.,"native ideal valve nonnegative flow");
                saw_open[j]=saw_open[j]||oracle.q[j]>1e-6;
                saw_closed[j]=saw_closed[j]||oracle.q[j]==0.;
            }
            for(const auto* f:{&oracle.p,&oracle.v,&oracle.q})x.insert(x.end(),f->begin(),f->end());
            exchange[0]+=(t1-t0)*oracle.q[0]*m3_per_ml;
            exchange[1]-=(t1-t0)*oracle.q[3]*m3_per_ml;
        }
        const auto before=z.checkpoint();
        require(x.size()==count*width,"active expanded BE shape");
        const auto d=z.field_linearization(t,h,x,w);
        for(double f:d.residual)near(f,0.,1e-8,0.,"active expanded vs native BE residual");
        // All derivatives are affine within a fixed valve active set.
        // Audit at a smooth, non-valved point including arbitrary old-volume
        // directions, not only pressure perturbations.
        if(!valve&&(widx%17==0)){
            Vector direction(x.size());
            for(std::size_t i=0;i<x.size();++i)direction[i]=.03*std::sin(double(i+1));
            const auto av=d.A(direction),inv=d.solve_A(av),cv=d.C(direction);
            auto xp=x,xm=x;
            constexpr double eps=.001;
            for(std::size_t i=0;i<x.size();++i){xp[i]+=eps*direction[i];xm[i]-=eps*direction[i];}
            const auto dp=z.field_linearization(t,h,xp,w),dm=z.field_linearization(t,h,xm,w);
            for(std::size_t i=0;i<x.size();++i){
                near(av[i],(dp.residual[i]-dm.residual[i])/(2*eps),1e-7,1e-6,"active expanded action");
                near(inv[i],direction[i],1e-8,1e-7,"active chronological inverse");
            }
            for(std::size_t j=0;j<2;++j)
                near(cv[j],(dp.volume[j]-dm.volume[j])/(2*eps),1e-16,1e-7,"active exchange action");
            // Solve the affine window from the actual field_initial guess.
            auto guess=z.field_initial(t,h).state;
            auto linear=z.field_linearization(t,h,guess,w);
            auto correction=linear.solve_A(linear.residual);
            for(std::size_t i=0;i<x.size();++i)
                near(guess[i]-correction[i],x[i],1e-7,1e-8,"active local correction vs native oracle");
        }
        if(widx==17){
            auto bad=x;bad[1]+=.01;bool rejected=false;
            try{z.accept_field(t,h,bad,w);}catch(const TrialFailure&){rejected=true;}
            require(rejected&&z.checkpoint()==before,"active invalid candidate rollback");
        }
        require(z.checkpoint()==before,"active pure residual/tangent");
        auto replay=z.clone();
        const auto actual=z.accept_field(t,h,x,w);
        if(widx==200){
            replay->restore_checkpoint(before);
            auto& restored=dynamic_cast<Cardio0DAdapter&>(*replay);
            require(restored.accept_field(t,h,x,w)==actual&&restored.checkpoint()==z.checkpoint(),"active phase-wrap checkpoint replay");
        }
        for(std::size_t j=0;j<2;++j)near(actual[j],exchange[j],1e-15,1e-8,"active accepted volume exchange");
        for(const auto member:{&State::p,&State::v,&State::q})
            for(std::size_t i=0;i<(oracle.*member).size();++i)
                near((z.state().*member)[i],(oracle.*member)[i],1e-8,1e-10,"active accepted native state");
        total_exchange+=actual[0]+actual[1];
        const double storage=(std::accumulate(z.state().v.begin(),z.state().v.end(),0.)-initial_v)*m3_per_ml;
        near(storage,total_exchange,2e-13,0.,"active global inventory");
        t=end;old_p=target;
    }
    for(std::size_t i=0;i<3;++i)
        require(hiE[i]-loE[i]>.5*cfg.nodes[i+1].ea,"all active laws must exercise varying elastance");
    if(valve){
        bool switched=false;
        for(std::size_t j=0;j<3;++j)switched=switched||(saw_open[j]&&saw_closed[j]);
        require(switched,"active fixture must exercise valve switching");
    }
    std::cout<<"Native active BE "<<(valve?"with ideal valves":"smooth")<<" one-beat-plus-wrap state, actions and volume parity passed\n";
}
// Native eliminated BE replay on a pressure-controlled circuit. Deliberate
// reverse pressure with positive q_old, closure, reopening, and signed K loss.
void inertial_quadratic_switching(){
    Config cfg;
    Node a;a.name="A";a.activation=Activation::pressure;a.pext=75.;
    Node b;b.name="B";b.activation=Activation::pressure;b.pext=75.;
    Node s;s.name="S";s.ep=.01;s.v0=20.;s.vinit=s.v0+75./s.ep;
    cfg.nodes={a,s,b};
    Branch d;d.name="diode";d.from="A";d.to="S";d.r=.5;d.l=.01;d.k=.08;d.valve=true;d.qinit=4.;
    Branch r;r.name="return";r.from="S";r.to="B";r.r=.7;r.k=.04;
    cfg.branches={d,r};
    Cardio0DAdapter z(cfg,{"A","B"},.001);
    require(z.supports_full_field_be()&&!z.supports_linear_be(),"native nonlinear branches expanded-only");
    constexpr std::size_t n=3,m=2,width=2*n+m,count=3;
    double t=0.;
    bool sustained=false,closed=false,reopened=false,negative=false,positive=false;
    for(const auto target:{std::pair<double,double>{72.,90.},{30.,65.},{100.,65.}}){
        const double h=.003,end=t+h;
        const Vector p{target.first*pa_per_mmhg,target.second*pa_per_mmhg};
        const PressureWaveform w{p,p,Waveform::held};
        auto oracle=z.state();Vector x,exchange(2);
        cfg.nodes[0].pext=target.first;cfg.nodes[2].pext=target.second;
        for(std::size_t k=1;k<=count;++k){
            const double t0=t+(end-t)*(double(k-1)/count),t1=k==count?end:t+(end-t)*(double(k)/count);
            const auto previous=oracle;
            oracle=Network(cfg).step(t1,t1-t0,oracle);
            const double dt=t1-t0,dp=oracle.p[0]-oracle.p[1],q=oracle.q[0];
            const double drive=dp+d.l/dt*previous.q[0];
            require(std::abs(drive)>1e-2&&q>=0.,"native inertial branch off kink");
            near((d.r+d.l/dt)*q+d.k*q*std::abs(q),std::max(0.,drive),1e-8,1e-10,"independent inertial momentum");
            const double qr=oracle.q[1];
            near(r.r*qr+r.k*qr*std::abs(qr),oracle.p[1]-oracle.p[2],1e-8,1e-10,"independent signed quadratic momentum");
            sustained|=dp<0.&&q>0.;
            if(closed&&q>1e-6)reopened=true;
            closed|=q==0.;
            negative|=qr<0.;positive|=qr>0.;
            for(const auto* f:{&oracle.p,&oracle.v,&oracle.q})x.insert(x.end(),f->begin(),f->end());
            exchange[0]+=dt*q*m3_per_ml;exchange[1]-=dt*qr*m3_per_ml;
        }
        require(x.size()==count*width,"nonlinear expanded BE shape");
        const auto saved=z.checkpoint();
        const auto a=z.field_linearization(t,h,x,w);
        for(double f:a.residual)near(f,0.,1e-8,0.,"nonlinear expanded native residual");
        Vector direction(x.size());
        for(std::size_t j=0;j<x.size();++j)direction[j]=.04*std::cos(double(j+1));
        const auto av=a.A(direction),inv=a.solve_A(av);
        auto xp=x,xm=x;constexpr double eps=.0001;
        for(std::size_t j=0;j<x.size();++j){xp[j]+=eps*direction[j];xm[j]-=eps*direction[j];}
        const auto ap=z.field_linearization(t,h,xp,w),am=z.field_linearization(t,h,xm,w);
        for(std::size_t j=0;j<x.size();++j){
            near(av[j],(ap.residual[j]-am.residual[j])/(2*eps),2e-7,1e-6,"nonlinear cross-substep action");
            near(inv[j],direction[j],1e-8,1e-7,"nonlinear chronological inverse");
        }
        auto wrong=x;wrong[2*n]+=.1;bool rejected=false;
        try{z.accept_field(t,h,wrong,w);}catch(const TrialFailure&){rejected=true;}
        require(rejected&&z.checkpoint()==saved,"nonlinear rejection and pure trial");
        auto restored=z.clone();
        const auto actual=z.accept_field(t,h,x,w);
        auto& replay=dynamic_cast<Cardio0DAdapter&>(*restored);
        replay.restore_checkpoint(saved);
        require(replay.accept_field(t,h,x,w)==actual&&replay.checkpoint()==z.checkpoint(),"nonlinear exact checkpoint replay");
        for(std::size_t i=0;i<2;++i)near(actual[i],exchange[i],1e-15,1e-8,"nonlinear native volume exchange");
        for(const auto member:{&State::p,&State::v,&State::q})
            for(std::size_t j=0;j<(oracle.*member).size();++j)
                near((z.state().*member)[j],(oracle.*member)[j],1e-8,1e-10,"nonlinear native accepted state");
        if(oracle.q[0]==0.)require(z.state().q[0]==0.,"closed inertial valve exact zero");
        t=end;
    }
    require(sustained&&closed&&reopened&&negative&&positive,"all inertial/diode/signed-loss regimes required");
    std::cout<<"Native inertial diode and signed quadratic BE action, history, inverse and acceptance passed\n";
}
int main()try{expanded_action_audit();native_full_field();diode_switching();inertial_quadratic_switching();
    active_elastance_beat(false);active_elastance_beat(true);
    Cardio0DAdapter a(circuit(),{"A","B"},.002);
    require(a.supports_linear_be(),"passive linear RLC support");
    const Vector p{12000.,9000.},end{12400.,9300.};
    finite_difference(a,0.,.006,{p,p,Waveform::held});
    finite_difference(a,0.,.0073,{p,end,Waveform::linear});
    finite_difference(a,0.,.006,{p,p,Waveform::linear});
    a.advance(0.,.006,p);
    finite_difference(a,.006,.005,{p,end,Waveform::linear});
    residual_and_monolithic();
    auto nonlinear=circuit();nonlinear.branches[0].k=.01;
    Cardio0DAdapter unsupported(nonlinear,{"A","B"},.002);
    require(unsupported.supports_full_field_be()&&!unsupported.supports_linear_be()&&unsupported.volume_jacobian(0.,.002,{p,p,Waveform::held}).empty(),
            "expanded nonlinear BE retains reduced FD fallback");
    bool refused=false;
    try{unsupported.linearize_be(0.,.002,unsupported.state().p,p);}catch(const std::invalid_argument&){refused=true;}
    require(refused,"nonlinear residual API should fail closed");
    std::cout<<"native analytic macro tangent, internal residual and full correction parity passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
