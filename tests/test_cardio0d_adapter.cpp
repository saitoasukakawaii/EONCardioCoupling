#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include "fsi_0d_fixture.hpp"
#include <eoncardiocoupling/reference_models.hpp>
#include <cmath>
#include <iostream>
#include <limits>
#include <sstream>
using namespace eon::cardio::coupling;
using namespace eon::cardio;
template<class Error,class Call>
void expect_waveform_error(Call call,const char* path){
    try{call();}catch(const Error&){return;}
    throw std::runtime_error(std::string("Malformed 0D waveform accepted by ")+path);
}
template<class Error>
void reject_waveform(Cardio0DAdapter& model,const PressureWaveform& w){
    constexpr double h=.001;
    expect_waveform_error<Error>([&]{model.advance_waveform(0.,h,w);},"advance_waveform");
    if(!model.supports_linear_be())return;
    expect_waveform_error<Error>([&]{model.volume_jacobian(0.,h,w);},"volume_jacobian");
    // Exercise both the single-step nodal API and an expanded BE window.
    for(double dt:{h,2*h}){
        const auto x=dt==h?model.state().p:model.field_initial(0.,dt).state;
        expect_waveform_error<Error>([&]{model.field_linearization(0.,dt,x,w);},"field_linearization");
        expect_waveform_error<Error>([&]{model.accept_field(0.,dt,x,w);},"accept_field");
    }
}
void waveform_contract_regression(const Config& cfg){
    Cardio0DAdapter model(cfg,{"port"},.001);
    const auto before=model.checkpoint();
    const double p=80*pa_per_mmhg;
    reject_waveform<std::invalid_argument>(model,{{p},{p},static_cast<Waveform>(99)});
    reject_waveform<std::invalid_argument>(model,{{p},{p+1.},Waveform::held});
    reject_waveform<std::invalid_argument>(model,{{},{p},Waveform::linear});
    reject_waveform<std::invalid_argument>(model,{{p},{},Waveform::linear});
    reject_waveform<std::invalid_argument>(model,{{p,p},{p,p},Waveform::held});
    reject_waveform<TrialFailure>(model,{{std::numeric_limits<double>::quiet_NaN()},{p},Waveform::held});
    reject_waveform<TrialFailure>(model,{{p},{std::numeric_limits<double>::infinity()},Waveform::linear});
    if(cfg.rk4&&!model.volume_jacobian(0.,.001,{{p},{p},Waveform::held}).empty())
        throw std::runtime_error("RK4 lost finite-difference fallback");
    if(model.checkpoint()!=before||model.last_native_substeps()!=0)
        throw std::runtime_error("Rejected waveform changed accepted 0D state");
}
void indexed_substep_regression(){
    Config cfg;
    Node port;port.name="port";port.activation=Activation::pressure;port.pext=80;
    Node storage;storage.name="storage";storage.ep=2;storage.vinit=40;storage.v0=5;
    Node reservoir;reservoir.name="reservoir";reservoir.activation=Activation::pressure;reservoir.pext=20;
    cfg.nodes={port,storage,reservoir};
    Branch a;a.name="proximal";a.from="port";a.to="storage";a.r=1;
    Branch b;b.name="distal";b.from="storage";b.to="reservoir";b.r=4;cfg.branches={a,b};
    Cardio0DAdapter adapter(cfg,{"port"},.0002);
    auto state=Network(cfg).initial();
    double time=0.;
    for(int k=0;k<1600;++k){
        const double target=.001*(k+1),h=target-time;
        const double p=(80.+2.*std::sin(5.*target))*pa_per_mmhg;
        cfg.nodes[0].pext=p/pa_per_mmhg;
        Network reference(cfg);double prev=time,volume=0.;
        for(int j=1;j<=5;++j){
            const double next=j==5?target:time+(target-time)*(static_cast<double>(j)/5.);
            // Pressure DOF is an algebraic BE iterate, not time history.
            state.p[0]=cfg.nodes[0].pext;
            state=reference.step(next,next-prev,state);
            volume+=(next-prev)*m3_per_ml*state.q[0];prev=next;
        }
        auto result=adapter.advance(time,h,{p});
        if(adapter.last_native_substeps()!=5||adapter.state().p!=state.p||adapter.state().q!=state.q||result.at(0)!=volume)
            throw std::runtime_error("0D nominal substep count differs from five indexed steps");
        time=target;
    }
    std::cout<<"0D five-substep long-clock replay passed\n";
}
// Original Boileau B3 RCR coefficients, zero initial gauge pressure.
// This is a new small numerical regression, not a published trajectory.
// Native 0D absolute Newton threshold 1e-8 mmHg used to accept a stale
// algebraic pressure at small nonzero commands, returning zero exchange.
void exact_pressure_port_regression(){
    constexpr double Rp=11752000.,Rd=111670000.,C=1.0163e-8,h=2.984375e-5;
    Config cfg;cfg.rk4=false;
    Node port;port.name="port";port.activation=Activation::pressure;port.pext=0.;
    Node store;store.name="store";store.ep=m3_per_ml/(C*pa_per_mmhg);store.v0=20.;store.vinit=20.;
    Node distal;distal.name="distal";distal.activation=Activation::pressure;distal.pext=0.;
    cfg.nodes={port,store,distal};
    Branch a;a.name="Rp";a.from="port";a.to="store";a.r=Rp*m3_per_ml/pa_per_mmhg;
    Branch b;b.name="Rd";b.from="store";b.to="distal";b.r=Rd*m3_per_ml/pa_per_mmhg;
    cfg.branches={a,b};
    const auto be=[&](double old,double p,double dt){
        return (C*old+dt*p/Rp)/(C+dt*(1./Rp+1./Rd));
    };
    for(double p:{-1.25e-6,-.5e-6,.5e-6,1.25e-6,1.5e-6}){
        Cardio0DAdapter model(cfg,{"port"},h);
        const auto result=model.advance(0.,h,{p});
        const double pc=be(0.,p,h),expect=h*(p-pc)/Rp;
        if(result.size()!=1||result[0]*p<=0.||
           std::abs(result[0]-expect)>h*2e-17||
           std::abs(model.state().p[0]-p/pa_per_mmhg)>1e-16||
           std::abs(model.state().p[1]*pa_per_mmhg-pc)>1e-9||
           model.last_native_substeps()!=1)
            throw std::runtime_error("Small prescribed BE pressure / RCR flow deadband");
        if(std::abs(model.storage_change_m3()-result[0]-model.other_external_inward_m3())>1e-18)
            throw std::runtime_error("Small-pressure native inventory");
    }
    // Every BE ramp endpoint is a known algebraic constraint. Ensure the
    // correction is applied after setting the current substep's command.
    Cardio0DAdapter ramp(cfg,{"port"},h);
    constexpr double final=1.2e-6;
    double pc=0.,volume=0.;
    for(int k=1;k<=4;++k){
        const double p=final*double(k)/4.;
        pc=be(pc,p,h);volume+=h*(p-pc)/Rp;
    }
    const auto v=ramp.advance_waveform(0.,4*h,{{0.},{final},Waveform::linear});
    if(ramp.last_native_substeps()!=4||v[0]<=0.||std::abs(v[0]-volume)>4*h*2e-17||
       std::abs(ramp.state().p[0]-final/pa_per_mmhg)>1e-16)
        throw std::runtime_error("Small-pressure BE ramp boundary deadband");
    // Exercise the actual interface Newton solve, using an independently
    // computed exact one-step RCR conductance and a resistor reservoir.
    for(double source:{-1e-6,1e-6}){
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(std::make_unique<Resistor>(Rp,source));
        m.push_back(std::make_unique<Cardio0DAdapter>(cfg,std::vector<std::string>{"port"},h));
        Coupler c(std::move(m),{{"terminal",{{0,0},{1,0}},0.}});
        Options o;o.abs_flow_tol=1e-16;o.rel_flow_tol=1e-10;o.flow_scale_m3_s=1e-7;
        const auto report=c.step(h,o);
        const double gain=h/Rp/(C+h*(1./Rp+1./Rd)),p=source/(2.-gain);
        const double expected=h*(p-be(0.,p,h))/Rp;
        const auto& z=dynamic_cast<const Cardio0DAdapter&>(c.model(1));
        if(std::abs(report.pressure_pa.at(0)-p)>2e-9||
           std::abs(report.inward_volume_m3.at(1).at(0)-expected)>h*2e-16||
           std::abs(z.state().p.at(0)-report.pressure_pa.at(0)/pa_per_mmhg)>1e-16||
           std::abs(report.junction_volume_residual_m3.at(0))>h*1.2e-16)
            throw std::runtime_error("Small-pressure coupled interface root");
    }
    std::cout<<"Exact prescribed-pressure BE/RCR regression: both signs, ramp, interface Newton\n";
}
int main(){try{
    exact_pressure_port_regression();
    indexed_substep_regression();
    fsi_fixture::verify_pressure_perturbations();
    std::cout<<"FSI synthetic 0D pressure perturbation analytic test passed\n";
    for(bool rk4:{false,true}){
        Config cfg;cfg.rk4=rk4;
        Node port;port.name="port";port.activation=Activation::pressure;port.pext=80;
        Node storage;storage.name="storage";storage.ep=2;storage.vinit=40;storage.v0=5;
        Node reservoir;reservoir.name="reservoir";reservoir.activation=Activation::pressure;reservoir.pext=20;
        cfg.nodes={port,storage,reservoir};
        Branch a;a.name="proximal";a.from="port";a.to="storage";a.r=1;
        Branch b;b.name="distal";b.from="storage";b.to="reservoir";b.r=4;
        cfg.branches={a,b};
        waveform_contract_regression(cfg);
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(std::make_unique<Resistor>(1e7,10000));
        m.push_back(std::make_unique<Cardio0DAdapter>(cfg,std::vector<std::string>{"port"},0.0002));
        Coupler c(std::move(m),{{"j",{{0,0},{1,0}},80*pa_per_mmhg}});
        auto restart=c.clone();
        for(int k=0;k<20;++k){auto report=c.step(.001);const auto& model=dynamic_cast<const Cardio0DAdapter&>(c.model(1));
            const auto& source=dynamic_cast<const Resistor&>(c.model(0));
            double balance=model.storage_change_m3()-model.other_external_inward_m3()+source.reservoir_volume_m3();
            if(!std::isfinite(balance)||std::abs(balance)>1e-10||std::abs(report.junction_volume_residual_m3[0])>1e-12)
                throw std::runtime_error("0D coupling volume balance failed");
        }
        std::stringstream checkpoint;c.save_checkpoint(checkpoint);
        const auto payload=checkpoint.str();
        restart.load_checkpoint(checkpoint);
        if(dynamic_cast<const Cardio0DAdapter&>(restart.model(1)).last_native_substeps()!=0)
            throw std::runtime_error("0D restore retained stale step diagnostics");
        for(int k=0;k<5;++k){
            auto a=c.step(.001),b=restart.step(.001);
            if(a.pressure_pa!=b.pressure_pa||a.inward_volume_m3!=b.inward_volume_m3)
                throw std::runtime_error("Native 0D restart replay mismatch");
        }
        const auto old_time=restart.time_s();
        auto invalid=payload;
        const auto begin=std::string("EONCOUPLE 1 ").size();
        invalid.replace(begin,invalid.find(' ',begin)-begin,"123");
        bool rejected=false;
        try{std::istringstream input(invalid);restart.load_checkpoint(input);}
        catch(const std::invalid_argument&){rejected=true;}
        if(!rejected||restart.time_s()!=old_time)throw std::runtime_error("Checkpoint clock rollback failure");
        Cardio0DAdapter ramp(cfg,{"port"},.001);
        PressureWaveform w{{80*pa_per_mmhg},{100*pa_per_mmhg},Waveform::linear};
        if(rk4){
#ifdef EON_CARDIO0D_STAGE_WAVEFORM
            // Independent exact linear R-C forced solution in upstream units.
            // p' + lambda p = A + B*t, p_in(t)=80+20*t/T.
            constexpr double T=.4,lambda=2.5,A=170.,B=40./T;
            const double p0=ramp.state().p[1],one=-std::expm1(-lambda*T);
            const double exact=p0*std::exp(-lambda*T)+A/lambda*one+B/lambda*(T-one/lambda);
            const double integral=(A*T+B*T*T/2-(exact-p0))/lambda;
            const double exact_volume=(90*T-integral)*m3_per_ml;
            double previous=0;
            for(double h:{.1,.05,.025,.0125}){
                Cardio0DAdapter a(cfg,{"port"},h);
                auto v=a.advance_waveform(0,T,w);
                const double error=std::abs(a.state().p[1]-exact);
                const double ve=std::abs(v[0]-exact_volume);
                if(!(error>0&&std::isfinite(error))||std::abs(a.state().p[0]-100)>1e-10||
                   std::abs(a.storage_change_m3()-v[0]-a.other_external_inward_m3())>1e-15||
                   ve>1e-6*error+1e-15||(previous>0&&previous/error<12.))
                    throw std::runtime_error("Stage RK4 ramp convergence or volume audit failed");
                std::cout<<"RK4 ramp h="<<h<<" pressure_error_mmHg="<<error
                         <<" port_volume_error_m3="<<ve<<" order="<<(previous>0?std::log2(previous/error):0.)<<'\n';
                previous=error;
            }
            if(previous>1e-6)throw std::runtime_error("RK4 ramp finest-step accuracy");
#else
            bool refused=false;try{ramp.advance_waveform(0,.004,w);}catch(const std::invalid_argument&){refused=true;}
            if(!refused)throw std::runtime_error("Unsupported variable-pressure RK4 accepted");
#endif
        }else{
            double p=ramp.state().p[1],expected=0;
            for(int k=1;k<=4;++k){const double pin=80+5*k;
                p=(p+.001*2*(pin+20./4))/(1+.001*2*(1+1./4));
                expected+=.001*(pin-p)*m3_per_ml;
            }
            auto v=ramp.advance_waveform(0,.004,w);
            if(ramp.last_native_substeps()!=4||std::abs(v[0]-expected)>1e-12||std::abs(ramp.state().p[1]-p)>1e-5)
                throw std::runtime_error("BE ramp discrete analytic reference mismatch");
        }
    }
    std::cout<<"0D backward Euler and RK4 adapter tests passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
