#include <eoncardiocoupling/periodic.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <cmath>
#include <iostream>
using namespace eon::cardio::coupling;
void require(bool x,const char* msg){if(!x)throw std::runtime_error(msg);}
class PeriodicReservoir final:public Model {
public:
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<PeriodicReservoir>(*this);}
    Vector advance(double t,double h,const Vector& p)override{
        const double target=12000+1000*std::cos(2*std::acos(-1.)*(t+h)/.2);
        return {h*(p.at(0)-target)/2e7};
    }
    Matrix volume_jacobian(double,double h,const PressureWaveform&)const override{return {{h/2e7}};}
};
class NoSliver final:public Model {
public:
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<NoSliver>(*this);}
    Vector advance(double,double h,const Vector& p)override{
        if(h<1e-5)throw TrialFailure("roundoff-sized macro step");
        if(h>.001+1e-14)throw TrialFailure("step above maximum");
        return {h*(p.at(0)-9000.)/1e8};
    }
    Matrix volume_jacobian(double,double h,const PressureWaveform&)const override{return {{h/1e8}};}
};
Coupler make(){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<PeriodicReservoir>());
    m.push_back(std::make_unique<Windkessel>(3e7,1e-8,8e7,5000,9000));
    return Coupler(std::move(m),{{"rc",{{0,0},{1,0}},11400}});
}
int main()try{
    auto state=[](const Coupler& c){return Vector{dynamic_cast<const Windkessel&>(c.model(1)).pressure_pa()};};
    PeriodicOptions p;p.period_s=.2;p.phases=20;p.max_step_s=.01;p.max_cycles=80;
    p.consecutive=2;p.pressure_abs_pa=.001;p.flow_abs_m3_s=1e-12;p.relative=1e-9;p.state_abs={.001};
    Options o;o.abs_flow_tol=1e-15;o.rel_flow_tol=1e-10;
    auto c=make();auto r=run_periodic(c,p,state,o);
    require(r.converged&&r.stable_cycles==2&&r.cycles>2,"periodic convergence");
    require(c.time_s()==p.period_s*r.cycles&&r.last_cycle.size()==p.phases,"phase clock");
    require(r.worst_scaled_error<=1&&r.last_cycle.front().size()==4,"phase channels");
    double lo=1e20,hi=-1e20;
    for(auto& row:r.last_cycle){lo=std::min(lo,row[0]);hi=std::max(hi,row[0]);}
    require(hi-lo>100,"nonconstant periodic pressure");
    auto next=run_periodic(c,p,state,o);
    require(next.converged&&next.cycles==3,"repeat stable orbit");
    // A drifting amplitude has identical integer-period endpoints but differs
    // at internal phases. Full-cycle comparison must reject false convergence.
    auto d=c.clone();auto q=p;q.max_cycles=4;q.state_abs={.001,.001};
    auto drift=[&](const Coupler& z){
        auto s=state(z);s.push_back(z.time_s()*std::sin(2*std::acos(-1.)*z.time_s()/p.period_s));return s;
    };
    auto bad=run_periodic(d,q,drift,o);
    require(!bad.converged&&bad.cycles==4&&bad.worst_scaled_error>1,"phase drift rejected");
    auto f=make();auto before=f.pressure_pa();
    bool failed=false;try{run_periodic(f,p,[&](const Coupler& z){
        if(z.time_s()>.1)throw TrialFailure("observer failed");
        return state(z);},o);}
    catch(const TrialFailure&){failed=true;}
    require(failed&&f.time_s()==0&&f.pressure_pa()==before,"failed beat is transactional");
    // Reproduce the long-clock regression: .02 s phase windows at .001 s
    // nominal step previously generated a tiny terminal step near t=1.02.
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<NoSliver>());
    m.push_back(std::make_unique<NoSliver>());
    Coupler sliver(std::move(m),{{"p",{{0,0},{1,0}},9000.}});
    auto q2=p;q2.period_s=.8;q2.phases=40;q2.max_step_s=.001;q2.max_cycles=4;
    std::size_t observed=0;double last_end=0.;
    auto fixed=run_periodic(sliver,q2,[](const Coupler&){return Vector{1.};},o,{},
        [&](const Coupler& accepted,const StepReport& step,std::size_t beat,std::size_t phase,std::size_t window){
            const auto n=static_cast<std::size_t>(std::ceil((q2.period_s/q2.phases)/q2.max_step_s));
            require(beat==observed/(q2.phases*n)+1&&phase==(observed/n)%q2.phases+1&&window==observed%n+1,
                    "accepted window observer index");
            require(step.start_s==last_end&&step.end_s==accepted.time_s()&&step.end_s>step.start_s&&step.rejected_steps==0,
                    "accepted window observer clock");
            last_end=step.end_s;++observed;
        });
    require(fixed.converged&&fixed.cycles==3&&fixed.rejected_steps==0&&
            sliver.time_s()==.8*3,"indexed phase subwindow regression");
    const auto expected=static_cast<std::size_t>(std::ceil((q2.period_s/q2.phases)/q2.max_step_s));
    require(fixed.accepted_steps==fixed.cycles*q2.phases*expected&&observed==fixed.accepted_steps&&last_end==sliver.time_s(),
            "phase discretization changed across beats");
    std::cout<<"periodic convergence: "<<r.cycles<<" cycles, error "<<r.worst_scaled_error
             <<", peak-to-peak Pa "<<hi-lo<<", drift rejected\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
