#include <eoncardiocoupling/reference_models.hpp>
#include <cmath>
#include <iostream>
#include <stdexcept>
using namespace eon::cardio::coupling;
namespace {
void require(bool ok,const char* why){if(!ok)throw std::runtime_error(why);}
void near(double a,double b,double tol,const char* why){require(std::isfinite(a)&&std::abs(a-b)<=tol,why);}
template<class E,class F> void throws(F f,const char* why){try{f();}catch(const E&){return;}throw std::runtime_error(why);}
class LimitModel final:public Model {
public:
    explicit LimitModel(double h,bool bad=false):h_(h),bad_(bad){}
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<LimitModel>(*this);}
    Vector advance(double,double h,const Vector& p)override{
        ++calls; if(h>h_)throw TrialFailure("too large");if(bad_)return {};
        return {h*(p[0]-2000)/1e8};
    }
    int calls=0;
private:double h_;bool bad_;
};
class Nonlinear final:public Model {
public:
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<Nonlinear>(*this);}
    Vector advance(double,double h,const Vector& p)override{
        double x=p[0]/1000;return {h*1e-6*x*x*x};
    }
};
void resistor_test(){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Resistor>(1e8,10000));
    m.push_back(std::make_unique<Resistor>(2e8,4000));
    m.push_back(std::make_unique<Resistor>(2e8,8000));
    Coupler c(std::move(m),{{"junction",{{0,0},{1,0},{2,0}},1000}});
    const auto r=c.step(.01);
    near(r.pressure_pa[0],8000,1e-5,"three-port exact pressure");
    near(r.inward_volume_m3[0][0],-2e-7,1e-14,"signed source volume");
    near(r.junction_volume_residual_m3[0],0,1e-13,"junction volume residual");
}
void windkessel_test(){
    Windkessel w(2e7,1e-8,8e7,5000,9000);
    const double h=.02,p=11000;
    const auto v=w.advance(0,h,{p});
    const double expected=(1e-8/h*9000+p/2e7+5000/8e7)/(1e-8/h+1/2e7+1/8e7);
    near(w.pressure_pa(),expected,1e-10,"RCR backward Euler analytic state");
    near(v[0],w.storage_change_m3()+w.reservoir_volume_m3(),1e-18,"RCR inventory");
}
void characteristic_test(){
    LinearTube b(.2,2e-4,1000,5,20,10000,0,1);
    const double h=.002,z=b.characteristic_impedance();
    auto v=b.advance(0,h,{10100,10000});
    auto p=b.cell_pressure_pa();auto q=b.cell_forward_flow_m3_s();
    near(p[0],10100,1e-10,"CFL-one characteristic wave");near(p[1],10000,1e-10,"finite wave speed");
    near(q[0],100/z,1e-15,"characteristic impedance");
    near(v[0],h*100/z,1e-18,"proximal flux");near(v[1],0,1e-18,"distal flux");
    near(b.storage_change_m3(),v[0]+v[1],1e-18,"1D volume balance");
    for(int i=1;i<=19;++i)b.advance(i*h,h,{10100,10000});
    near(b.cell_pressure_pa().back(),10100,1e-8,"pulse arrival after L/c");
    v=b.advance(20*h,h,{10100,10000});require(v[1]<0,"distal outward flow sign");
}
void coupled_test(){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Resistor>(2e7,12000));
    m.push_back(std::make_unique<LinearTube>(.3,3e-4,1060,5,30,10000));
    m.push_back(std::make_unique<Windkessel>(2e7,1e-8,9e7,5000,10000));
    Coupler c(std::move(m),{{"in",{{0,0},{1,0}},9500},{"out",{{1,1},{2,0}},9500}});
    for(int i=0;i<100;++i){
        const auto& tube0=dynamic_cast<const LinearTube&>(c.model(1));
        const auto old=tube0.storage_change_m3();
        auto r=c.step(.003); const auto& tube=dynamic_cast<const LinearTube&>(c.model(1));
        const auto& a=dynamic_cast<const Resistor&>(c.model(0));const auto& d=dynamic_cast<const Windkessel&>(c.model(2));
        near(tube.storage_change_m3()-old,r.inward_volume_m3[1][0]+r.inward_volume_m3[1][1],1e-16,"subcycled 1D balance");
        for(double v:r.junction_volume_residual_m3)near(v,0,1e-13,"multiport junction residual");
        near(tube.storage_change_m3()+d.storage_change_m3()+a.reservoir_volume_m3()+d.reservoir_volume_m3(),0,1e-11,"global inventory with reservoirs");
    }
    near(c.time_s(),.3,1e-14,"common time");
}
void rollback_test(){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Resistor>(1e8,10000));m.push_back(std::make_unique<LimitModel>(.005));
    Coupler c(std::move(m),{{"j",{{0,0},{1,0}},1000}});
    throws<TrialFailure>([&]{c.step(.01);},"failed advance must throw");
    near(c.time_s(),0,0,"time rollback");near(c.pressure_pa()[0],1000,0,"pressure rollback");
    near(dynamic_cast<const Resistor&>(c.model(0)).reservoir_volume_m3(),0,0,"first model rollback");
    require(dynamic_cast<const LimitModel&>(c.model(1)).calls==0,"second model rollback");
    auto r=c.step_with_retry(.02,.001);
    near(r.end_s,.005,1e-15,"retry halved twice");require(r.rejected_steps==2,"retry count");
    require(dynamic_cast<const LimitModel&>(c.model(1)).calls==1,"only one accepted trial state");
    std::vector<std::unique_ptr<Model>> bad;
    bad.push_back(std::make_unique<Resistor>(1e8,10000));bad.push_back(std::make_unique<LimitModel>(1,true));
    Coupler b(std::move(bad),{{"j",{{0,0},{1,0}},1000}});
    throws<std::logic_error>([&]{b.step_with_retry(.01,.001);},"contract errors cannot be retried as numerical failures");
    near(b.time_s(),0,0,"contract error rollback");
}
void nonlinear_test(){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Resistor>(1e8,10000));m.push_back(std::make_unique<Nonlinear>());
    Coupler c(std::move(m),{{"j",{{0,0},{1,0}},100}});
    auto r=c.step(.001);
    const double p=r.pressure_pa[0];near((p-10000)/1e8+1e-6*std::pow(p/1000,3),0,1e-12,"nonlinear residual");
    require(r.newton_iterations>1,"nonlinear iteration exercised");
}
void convergence_test(){
    // Independent continuous solution: two series upstream resistors, one
    // compliant chamber, and one distal resistor to a fixed reservoir.
    const double rs=2e7,rp=3e7,rd=8e7,C=1e-8,ps=12000,pd=5000,p0=9000,T=.4;
    const double ru=rs+rp, peq=(ps/ru+pd/rd)/(1/ru+1/rd);
    const double exact=peq+(p0-peq)*std::exp(-T*(1/ru+1/rd)/C);
    auto error=[&](int n){
        std::vector<std::unique_ptr<Model>> m;
        m.push_back(std::make_unique<Resistor>(rs,ps));
        m.push_back(std::make_unique<Windkessel>(rp,C,rd,pd,p0));
        Coupler c(std::move(m),{{"j",{{0,0},{1,0}},p0}});
        for(int i=0;i<n;++i)c.step(T/n);
        return std::abs(dynamic_cast<const Windkessel&>(c.model(1)).pressure_pa()-exact);
    };
    const double a=error(20),b=error(40),c=error(80);
    require(a>b&&b>c&&a/b>1.8&&b/c>1.8&&a/b<2.2&&b/c<2.2,
            "first-order temporal convergence against continuous RC solution");
}
void topology_test(){
    std::vector<std::unique_ptr<Model>> m;m.push_back(std::make_unique<Resistor>(1e8,0));
    throws<std::invalid_argument>([&]{Coupler c(std::move(m),{{"j",{{0,0},{0,0}},0}});},"duplicate endpoint rejected");
    std::vector<std::unique_ptr<Model>> n;n.push_back(std::make_unique<LinearTube>(.3,3e-4,1060,5,30,10000));
    n.push_back(std::make_unique<Resistor>(1e8,0));
    throws<std::invalid_argument>([&]{Coupler c(std::move(n),{{"j",{{0,0},{1,0}},0}});},"unconnected endpoint rejected");
}
}
int main(){try{resistor_test();windkessel_test();characteristic_test();coupled_test();rollback_test();nonlinear_test();convergence_test();topology_test();std::cout<<"8 coupling test groups passed\n";return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
