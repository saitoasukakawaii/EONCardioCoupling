#include <eoncardiocoupling/reference_models.hpp>
#include <eoncardiocoupling/domain_adapter.hpp>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
using namespace eon::cardio::coupling;
void req(bool b,const char* s){if(!b)throw std::runtime_error(s);}
void near(double a,double b,double t,const char* s){req(std::isfinite(a)&&std::abs(a-b)<=t,s);}
Coupler rc(){std::vector<std::unique_ptr<Model>> m;m.push_back(std::make_unique<Resistor>(2e7,12000));m.push_back(std::make_unique<Windkessel>(3e7,1e-8,8e7,5000,9000));return Coupler(std::move(m),{{"rc",{{0,0},{1,0}},10800}});}
// Direct continuous ODE solution, not a call to a production residual.
double exact(double T){double peq=(12000./5e7+5000./8e7)/(1./5e7+1./8e7);return peq+(9000-peq)*std::exp(-T*(1./5e7+1./8e7)/1e-8);}
void waveform(){
    double err[3];for(int i=0;i<3;++i){int n=10*(1<<i);auto c=rc();Options o;o.waveform=Waveform::linear;o.abs_flow_tol=1e-15;o.rel_flow_tol=1e-11;
        for(int k=0;k<n;++k)c.step(.4/n,o);
        err[i]=std::abs(dynamic_cast<const Windkessel&>(c.model(1)).pressure_pa()-exact(.4));
    }
    std::cout<<"linear ramp RC errors Pa: "<<err[0]<<' '<<err[1]<<' '<<err[2]<<'\n';req(err[0]/err[1]>3.5&&err[1]/err[2]>3.5,"linear waveform convergence");
    Windkessel w(3e7,1e-8,8e7,5000,9000);PressureWaveform p{{10000},{12000},Waveform::linear};auto a=w.volume_jacobian(0,.03,p);auto z=w;p.end_pa[0]+=1;
    auto q=z.advance_waveform(0,.03,p);p.end_pa[0]-=1;auto v=w.advance_waveform(0,.03,p);
    near(q[0]-v[0],a[0][0],1e-17,"analytic ramp derivative");near(v[0],w.storage_change_m3()+w.reservoir_volume_m3(),1e-18,"ramp conservation");
}
void sparse(){
    auto make=[](){std::vector<std::unique_ptr<Model>> m;std::vector<Junction> j(24);for(std::size_t i=0;i<j.size();++i){j[i].name="node"+std::to_string(i);j[i].initial_pressure_pa=8000;
        m.push_back(std::make_unique<Resistor>(1e8,6000+100*i));j[i].ports.push_back({i,0});}
        for(std::size_t i=1;i<j.size();++i){std::size_t k=m.size();m.push_back(std::make_unique<Chamber>(2e7,2e7,1e8,1e8,1.,80e-6));j[i-1].ports.push_back({k,0});j[i].ports.push_back({k,1});}
        return Coupler(std::move(m),std::move(j));};
    auto dense=make(),sp=make(),fd=make();Options d;d.abs_flow_tol=1e-14;d.rel_flow_tol=1e-10;auto s=d;s.linear_solver=LinearSolver::sparse_gmres;s.parallel_models=4;auto f=d;f.analytic_jacobian=false;
    auto a=dense.step(.01,d),b=sp.step(.01,s),c=fd.step(.01,f);
    for(std::size_t i=0;i<a.pressure_pa.size();++i){near(a.pressure_pa[i],b.pressure_pa[i],1e-5,"sparse vs dense");near(a.pressure_pa[i],c.pressure_pa[i],1e-5,"analytic vs FD");}
    req(a.model_trials<c.model_trials,"analytic derivatives reduce model trials");req(b.linear_iterations>0,"GMRES used");
    std::cout<<"sparse 24 junctions: dense trials "<<a.model_trials<<", all-FD "<<c.model_trials<<", GMRES iterations "<<b.linear_iterations<<'\n';
}
void restart(){auto a=rc(),b=rc();for(int k=0;k<10;++k)a.step(.01);std::stringstream s;a.save_checkpoint(s);b.load_checkpoint(s);near(a.time_s(),b.time_s(),0,"checkpoint time");
    for(int k=0;k<10;++k){auto x=a.step(.01),y=b.step(.01);req(x.pressure_pa==y.pressure_pa&&x.inward_volume_m3==y.inward_volume_m3,"restart reproducibility");}
    std::stringstream invalid("EONCOUPLE 1 100 1 2\n\"wrong\" 0 2 0 0 1 0\n");const auto t=b.time_s();try{b.load_checkpoint(invalid);throw std::runtime_error("accepted invalid checkpoint");}catch(const std::invalid_argument&){}near(b.time_s(),t,0,"checkpoint rollback");
}
void adaptive(){auto a=rc();AdaptiveOptions tol;tol.pressure_abs_pa=.01;tol.pressure_rel=0;tol.volume_abs_m3=1e-10;tol.volume_rel=0;
    auto r=a.step_adaptive(.2,1e-5,{},tol);req(r.rejected_steps>0&&r.estimated_interface_error<=1&&r.end_s<.2,"adaptive reduction");
    auto b=rc();b.step(r.end_s/2);b.step(r.end_s-b.time_s());near(a.pressure_pa()[0],b.pressure_pa()[0],0,"accepted half path");
}
class Mock final:public DomainBackend{
public: std::unique_ptr<DomainBackend> clone()const override{return std::make_unique<Mock>(*this);}NativeExchange advance(double,double h,const PressureWaveform& p)override{++calls;Vector q{h*p.end_pa[0]/1e8,h*p.end_pa[1]/1e8};return {q,Vector{p.end_pa[0]*q[0],p.end_pa[1]*q[1]}};}int calls=0;};
void adapter(){DomainAdapter a(std::make_unique<Mock>(),{{"proximal",1},{"distal",-1}});auto q=a.advance(0,.01,{10000,5000});near(q[0],1e-6,1e-20,"proximal sign");near(q[1],-5e-7,1e-20,"distal sign");near(a.last_exchange().pressure_work_j->at(1),-.0025,1e-17,"native work sign");auto traction=pressure_traction(5000,{0,1,0});near(traction[1],-5000,0,"outward pressure traction");}
void serial_backend(){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<DomainAdapter>(std::make_unique<Mock>(),std::vector<NativePort>{{"a",1},{"b",1}}));
    m.push_back(std::make_unique<Resistor>(1e8,10000.));
    m.push_back(std::make_unique<Resistor>(1e8,5000.));
    Coupler c(std::move(m),{{"a",{{0,0},{1,0}},6000.},{"b",{{0,1},{2,0}},3000.}});
    Options o;o.parallel_models=2;bool refused=false;
    try{c.step(.01,o);}catch(const std::invalid_argument&){refused=true;}
    req(refused&&c.time_s()==0.,"collective/thread-affine model must reject async dispatch");
    o.parallel_models=1;c.step(.01,o);req(c.time_s()==.01,"serial backend still usable");
}
int main()try{waveform();sparse();restart();adaptive();adapter();serial_backend();std::cout<<"6 extended test groups passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
