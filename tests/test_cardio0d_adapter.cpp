#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <cmath>
#include <iostream>
#include <sstream>
using namespace eon::cardio::coupling;
using namespace eon::cardio;
int main(){try{
    for(bool rk4:{false,true}){
        Config cfg;cfg.rk4=rk4;
        Node port;port.name="port";port.activation=Activation::pressure;port.pext=80;
        Node storage;storage.name="storage";storage.ep=2;storage.vinit=40;storage.v0=5;
        Node reservoir;reservoir.name="reservoir";reservoir.activation=Activation::pressure;reservoir.pext=20;
        cfg.nodes={port,storage,reservoir};
        Branch a;a.name="proximal";a.from="port";a.to="storage";a.r=1;
        Branch b;b.name="distal";b.from="storage";b.to="reservoir";b.r=4;
        cfg.branches={a,b};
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
            bool refused=false;try{ramp.advance_waveform(0,.004,w);}catch(const std::invalid_argument&){refused=true;}
            if(!refused)throw std::runtime_error("Unsupported variable-pressure RK4 accepted");
        }else{
            double p=ramp.state().p[1],expected=0;
            for(int k=1;k<=4;++k){const double pin=80+5*k;
                p=(p+.001*2*(pin+20./4))/(1+.001*2*(1+1./4));
                expected+=.001*(pin-p)*m3_per_ml;
            }
            auto v=ramp.advance_waveform(0,.004,w);
            if(std::abs(v[0]-expected)>1e-12||std::abs(ramp.state().p[1]-p)>1e-5)
                throw std::runtime_error("BE ramp discrete analytic reference mismatch");
        }
    }
    std::cout<<"0D backward Euler and RK4 adapter tests passed\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
