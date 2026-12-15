#include <eoncardiocoupling/full_field_periodic.hpp>
#include <iostream>
using namespace eon::cardio::coupling;
namespace li=eon::cardio::coupling::linearization;
namespace {
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
class Port final:public FullFieldModel{
    double x_,t_=0.,max_h_;
    bool forcing_;
public:
    Port(double x,bool forcing,double max_h=1.):x_(x),max_h_(max_h),forcing_(forcing){}
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<Port>(*this);}
    Vector advance(double,double,const Vector&)override{throw std::logic_error("Condensed advance forbidden");}
    void validate_checkpoint_time(double t)const override{require(t==t_,"periodic backend clock");}
    FullFieldInitial field_initial(double t,double)const override{
        validate_checkpoint_time(t);return {{x_},{1e4},{1e4}};
    }
    li::DomainActions field_linearization(double t,double h,const Vector& x,const PressureWaveform& w)const override{
        validate_checkpoint_time(t);
        require(x.size()==1&&w.end_pa.size()==1,"periodic field shape");
        const double g=h/(forcing_?2e7:3e7),v=g*(w.end_pa[0]-x[0]);
        double f,a,b;
        if(forcing_){
            f=x[0]-(12000.+1000.*std::cos(2.*std::acos(-1.)*(t+h)/.2));
            a=1.;b=0.;
        }else{
            constexpr double C=1e-8,R=8e7;
            f=x[0]-x_-(v-h*(x[0]-5000.)/R)/C;
            a=1.+(g+h/R)/C;b=-g/C;
        }
        return li::make_dense_full_field_actions(li::DomainBlock{{f},{v},{{a}},{{b}},{{-g}},{{g}}});
    }
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform& w)override{
        if(h>max_h_)throw TrialFailure("Injected periodic step bound");
        auto d=field_linearization(t,h,x,w);
        if(std::abs(d.residual[0])>1e-6)throw TrialFailure("Unconverged periodic port");
        x_=x[0];t_=t+h;return d.volume;
    }
    double x()const{return x_;}
};
FullFieldCoupler make(double max_h=1.){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Port>(13000.,true,max_h));
    m.push_back(std::make_unique<Port>(9000.,false,max_h));
    return FullFieldCoupler(std::move(m),{{"rc",{{0,0},{1,0}},11400.}});
}
Vector observe(const FullFieldCoupler& c){
    return {dynamic_cast<const Port&>(c.model(0)).x(),dynamic_cast<const Port&>(c.model(1)).x()};
}
PeriodicOptions controls(){
    PeriodicOptions p;p.period_s=.2;p.phases=20;p.max_step_s=.01;p.max_cycles=80;
    p.consecutive=2;p.pressure_abs_pa=.001;p.flow_abs_m3_s=1e-12;p.relative=1e-9;
    p.state_abs={.001,.001};return p;
}
FullFieldOptions nonlinear(){
    FullFieldOptions o;o.internal_tol=1e-12;o.abs_flow_tol=1e-15;o.rel_flow_tol=1e-10;
    o.flow_scale_m3_s=1e-5;return o;
}
}
int main()try{
    const auto p=controls();const auto o=nonlinear();
    auto c=make();std::size_t published=0;
    const auto r=run_full_field_periodic(c,p,observe,o,{},[&](const PeriodicReport& b){
        require(b.cycles==++published&&c.time_s()==p.period_s*b.cycles,"callback after complete beat");
        require(b.last_cycle.size()==p.phases,"completed phase shape");
    });
    require(r.converged&&r.cycles>3&&r.stable_cycles==2&&r.worst_scaled_error<=1.,"full-field periodic convergence");
    require(c.time_s()==p.period_s*r.cycles&&published==r.cycles&&r.rejected_steps==0,"periodic accepted clock");
    double low=1e30,high=-1e30;
    for(const auto& row:r.last_cycle){
        require(row.size()==5&&std::abs(row[1]+row[2])<=1e-12,"phase mean inward flow balance");
        low=std::min(low,row[0]);high=std::max(high,row[0]);
    }
    require(high-low>100.,"nonconstant pressure orbit");
    const auto repeat=run_full_field_periodic(c,p,observe,o);
    require(repeat.converged&&repeat.cycles==3,"stable orbit repeat");
    auto drift=c.clone();auto q=p;q.max_cycles=4;q.state_abs.push_back(.001);
    const auto bad=run_full_field_periodic(drift,q,[&](const FullFieldCoupler& z){
        auto x=observe(z);x.push_back(z.time_s()*std::sin(2.*std::acos(-1.)*z.time_s()/p.period_s));return x;
    },o);
    require(!bad.converged&&bad.cycles==4&&bad.worst_scaled_error>1.,"phase drift despite matching phase-zero endpoints");

    // A failed second beat must leave exactly the same accepted numerical
    // history as an independent one-beat calculation.
    auto one=make();auto one_p=p;one_p.max_cycles=1;
    auto first=run_full_field_periodic(one,one_p,observe,o);
    auto failed=make();bool refused=false;
    try{run_full_field_periodic(failed,p,[&](const FullFieldCoupler& z){
        if(z.time_s()>.3)throw TrialFailure("observer fault");
        return observe(z);
    },o);}
    catch(const TrialFailure&){refused=true;}
    require(refused&&failed.time_s()==one.time_s()&&failed.pressure_pa()==one.pressure_pa()&&
        observe(failed)==observe(one),"failed whole beat rolled back");
    for(std::size_t k=0;k<2;++k)failed.model(k).validate_checkpoint_time(one.time_s());
    require(!first.converged&&first.cycles==1,"one beat cannot establish periodicity");

    // Check the limiter and retry are separate mechanisms, both landing on
    // the same exact phase clock with no skipped volume or tiny final step.
    auto limited=make(.006);
    const auto lr=run_full_field_periodic(limited,one_p,observe,o,[](const FullFieldCoupler&){return .006;});
    auto retried=make(.006);const auto rr=run_full_field_periodic(retried,one_p,observe,o);
    require(lr.rejected_steps==0&&rr.rejected_steps>0&&lr.accepted_steps>=20&&
        limited.time_s()==.2&&retried.time_s()==.2,"full-field step limiter and retry");
    // Recover phase means from actual accepted steps. Each nominal window
    // is split by the step cap or by retries, without changing the indices.
    for(bool cap:{false,true}){
        auto traced=make(.006);
        auto options=one_p;options.phases=10;
        Matrix volumes(options.phases,Vector(2,0.));
        Vector durations(options.phases,0.);
        double clock=0.;
        std::size_t calls=0,rejections=0;
        FullFieldPeriodicStepLimit limit;
        const std::size_t splits=cap?3:2;
        if(cap)limit=[](const FullFieldCoupler&){return .004;};
        const auto trace=run_full_field_periodic(traced,options,observe,o,limit,{},
            [&](const FullFieldCoupler& trial,const FullFieldReport& step,
                std::size_t beat,std::size_t phase,std::size_t window){
                require(beat==1&&phase==calls/(2*splits)+1&&window==(calls/splits)%2+1,"accepted step indices");
                require(step.start_s==clock&&step.end_s==trial.time_s()&&step.end_s>clock&&
                        trial.pressure_pa()==step.pressure_pa&&traced.time_s()==0.,"provisional step clock");
                for(std::size_t m=0;m<2;++m)
                    volumes.at(phase-1)[m]+=step.inward_volume_m3.at(m).at(0);
                durations.at(phase-1)+=step.end_s-clock;
                clock=step.end_s;++calls;rejections+=step.rejected_steps;
            });
        require(calls==20*splits&&calls==trace.accepted_steps&&rejections==trace.rejected_steps&&
                (cap?rejections==0:rejections>0)&&clock==traced.time_s(),"accepted callback counts");
        for(std::size_t j=0;j<options.phases;++j)
            for(std::size_t m=0;m<2;++m)
                require(std::abs(volumes[j][m]/durations[j]-trace.last_cycle[j][1+m])<1e-16,
                        "accepted volume reconstruction");
    }
    auto interrupted=make();refused=false;
    std::size_t commits=0;
    try{run_full_field_periodic(interrupted,p,observe,o,{},[&](const PeriodicReport&){++commits;},
        [](const FullFieldCoupler&,const FullFieldReport&,std::size_t beat,std::size_t phase,std::size_t){
            if(beat==2&&phase==3)throw TrialFailure("window observer fault");
        });}catch(const TrialFailure& e){refused=std::string(e.what())=="window observer fault";}
    require(refused&&commits==1&&interrupted.time_s()==one.time_s()&&
            interrupted.pressure_pa()==one.pressure_pa()&&observe(interrupted)==observe(one),
            "window observer rollback to last committed beat");

    auto blocked=make(.001);auto blocked_p=one_p;blocked_p.min_step_s=.009;
    refused=false;
    try{run_full_field_periodic(blocked,blocked_p,observe,o);}
    catch(const TrialFailure& e){
        refused=std::string(e.what()).find("Full-field periodic beat 1 phase 1 subwindow 1")==0;
    }
    require(refused&&blocked.time_s()==0.,"step failure context and rollback");
    auto invalid=make();refused=false;
    try{run_full_field_periodic(invalid,p,observe,o,[](const FullFieldCoupler& z){
        return z.time_s()>.1?std::numeric_limits<double>::quiet_NaN():.006;
    });}catch(const TrialFailure&){refused=true;}
    require(refused&&invalid.time_s()==0.&&observe(invalid)==Vector{13000.,9000.},"invalid limiter rollback");
    std::cout<<"full-field periodic cycles="<<r.cycles<<", worst="<<r.worst_scaled_error
        <<", repeat="<<repeat.cycles<<", retries="<<rr.rejected_steps<<"; drift and incomplete beats rejected\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
