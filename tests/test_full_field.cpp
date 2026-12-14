#include <eoncardiocoupling/full_field.hpp>
#include <iostream>
using namespace eon::cardio::coupling;
namespace li=eon::cardio::coupling::linearization;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
void near(double a,double b,double tol){require(std::isfinite(a)&&std::abs(a-b)<=tol,"full-field numerical mismatch");}
class Storage final:public FullFieldModel{
    double x_,time_=0.,bias_;bool fail_;
public:
    Storage(double x,double bias,bool fail=false):x_(x),bias_(bias),fail_(fail){}
    std::size_t port_count()const noexcept override{return 2;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<Storage>(*this);}
    Vector advance(double,double,const Vector&)override{throw std::logic_error("Condensed advance must not be used");}
    FullFieldInitial field_initial(double t,double)const override{
        if(t!=time_)throw std::invalid_argument("storage clock");
        return {{x_},{1.},{1.}};
    }
    li::DomainActions field_linearization(double t,double h,const Vector& x,const PressureWaveform& w)const override{
        if(t!=time_||x.size()!=1||w.end_pa.size()!=2)throw std::invalid_argument("storage shape");
        const double a=x[0],pressure=100.*(a+.2*a*a*a)+bias_,slope=100.*(1.+.6*a*a);
        const double g=h*1e-7,V=1e-5;
        Vector v{g*(w.end_pa[0]-pressure),.6*g*(w.end_pa[1]-pressure-20.)};
        li::DomainBlock b{{a-x_-(v[0]+v[1])/V},v,{{1.+1.6*g*slope/V}},
            {{-g/V,-.6*g/V}},{{-g*slope},{-.6*g*slope}},{{g,0.},{0.,.6*g}}};
        // Deliberately forbid inverse on dense full-field path.
        auto d=li::make_dense_actions(std::move(b));d.solve_A=[](const Vector&)->Vector{throw std::logic_error("Unexpected internal inverse");};return d;
    }
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform& w)override{
        auto d=field_linearization(t,h,x,w);
        if(fail_)throw TrialFailure("Injected acceptance failure");
        if(std::abs(d.residual[0])>1e-9)throw TrialFailure("Storage residual not converged");
        x_=x[0];time_=t+h;return d.volume;
    }
    void validate_checkpoint_time(double t)const override{if(time_!=t)throw std::invalid_argument("storage time");}
    double x()const{return x_;}
};
FullFieldCoupler make(bool fail=false){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Storage>(.7,20.));
    m.push_back(std::make_unique<Storage>(1.4,-10.,fail));
    return FullFieldCoupler(std::move(m),{{"A",{{0,0},{1,0}},180.},{"B",{{0,1},{1,1}},210.}});
}
// A backend can return an accepted exchange that agrees with each trial
// port within the receipt tolerance but violates a stricter global balance.
class ReceiptModel final:public FullFieldModel{
    double time_=0.,volume_,bias_;
public:
    ReceiptModel(double volume,double bias=0.):volume_(volume),bias_(bias){}
    std::size_t port_count()const noexcept override{return 1;}
    std::unique_ptr<Model> clone()const override{return std::make_unique<ReceiptModel>(*this);}
    Vector advance(double,double,const Vector&)override{throw std::logic_error("Condensed advance must not be used");}
    FullFieldInitial field_initial(double t,double)const override{
        validate_checkpoint_time(t);return {{0.},{1.},{1.}};
    }
    li::DomainActions field_linearization(double t,double,const Vector& x,const PressureWaveform&)const override{
        validate_checkpoint_time(t);
        return li::make_dense_actions(li::DomainBlock{{x.at(0)},{volume_},{{1.}},{{0.}},{{0.}},{{0.}}});
    }
    Vector accept_field(double t,double h,const Vector&,const PressureWaveform&)override{
        validate_checkpoint_time(t);time_=t+h;return {volume_+bias_};
    }
    void validate_checkpoint_time(double t)const override{if(t!=time_)throw std::invalid_argument("Receipt clock");}
};
void test_committed_ledger(){
    const double volume=1e-6,bias=5e-17;
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<ReceiptModel>(volume));
    models.push_back(std::make_unique<ReceiptModel>(-volume,bias));
    FullFieldCoupler c(std::move(models),{{"receipt",{{0,0},{1,0}},100.}});
    FullFieldOptions o;o.rel_flow_tol=0.;o.abs_flow_tol=1e-18;
    const auto p=c.pressure_pa();
    bool refused=false;
    try{c.step(1.,o);}catch(const TrialFailure& e){
        refused=std::string(e.what())=="Full-field committed junction balance above tolerance";
    }
    require(refused&&c.time_s()==0.&&c.pressure_pa()==p,"Actual accepted ledger must reject unbalanced commit");
    c.model(0).validate_checkpoint_time(0.);
    c.model(1).validate_checkpoint_time(0.);
    o.abs_flow_tol=1e-15;
    const auto report=c.step(1.,o);
    require(c.time_s()==1.&&report.newton_iterations==0,"Balanced receipt must commit without a Newton correction");
    near(report.inward_volume_m3.at(0).at(0),volume,0.);
    near(report.inward_volume_m3.at(1).at(0),-volume+bias,0.);
    near(report.junction_volume_residual_m3.at(0),volume+(-volume+bias),0.);
    require(report.junction_volume_residual_m3.at(0)!=0.,"Report must use committed rather than trial exchange");
    c.model(0).validate_checkpoint_time(1.);
    c.model(1).validate_checkpoint_time(1.);
}
int main()try{
    test_committed_ledger();
    // A=0 (cannot condense) but the full two-by-two system is invertible.
    li::DomainActions a,b;
    a.residual={-2.};a.volume={-4.};
    a.A=[](const Vector&){return Vector{0.};};
    a.B=[](const Vector& x){return x;};a.C=[](const Vector& x){return x;};
    a.D=[](const Vector&){return Vector{0.};};
    const auto empty=[](const Vector&){return Vector{};};
    b.volume={0.};b.A=empty;b.B=empty;b.C=[](const Vector&){return Vector{0.};};b.D=[](const Vector& x){return x;};
    li::FullFieldOperator op({a,b},{{0},{0}},1,{{{0.},{2.},{3.}},{{},{},{}}},5.,7.);
    auto z=li::solve_full_field(op);auto dx=op.correction(z.direction);
    near(dx.pressure_pa[0],2.,1e-12);near(dx.state[0][0],2.,1e-12);
    // Repeated port alias: both local pressure columns are gathered from
    // the same global p; all exchange rows scatter by addition.
    li::DomainBlock block{{1.},{2.,3.},{{4.}},{{1.,2.}},{{3.},{4.}},{{5.,6.},{7.,8.}}};
    li::FullFieldOperator alias({li::make_dense_actions(block)},{{0,0}},1,{{{0.},{1.},{1.}}},1.,1.);
    auto y=alias.apply({2.,3.});near(y[0],17.,1e-12);near(y[1],92.,1e-12);
    auto exact=li::solve_full_field(alias);
    auto pc=alias.block_preconditioner();
    auto test=pc({1.,2.});auto ay=alias.apply(test);
    near(ay[0],1.,1e-12);near(ay[1],2.,1e-12);
    auto c=make();FullFieldOptions o;o.internal_tol=1e-11;o.abs_flow_tol=1e-14;
    o.pressure_scale_pa=100.;o.flow_scale_m3_s=1e-5;
    for(double h:{.03,.02,.04}){
        const auto old0=static_cast<const Storage&>(c.model(0)).x(),old1=static_cast<const Storage&>(c.model(1)).x();
        const auto r=c.step(h,o);
        require(r.newton_iterations>=2&&r.field_state.size()==2&&r.max_scaled_internal_residual<=o.internal_tol,"nonlinear full-field solve not exercised");
        const double x0=static_cast<const Storage&>(c.model(0)).x(),x1=static_cast<const Storage&>(c.model(1)).x();
        near(x0+x1,old0+old1,1e-10);
        const auto pressure=[](double x,double b){return 100.*(x+.2*x*x*x)+b;};
        const double p0=.5*(pressure(x0,20.)+pressure(x1,-10.));
        near(r.pressure_pa[0],p0,1e-8);near(r.pressure_pa[1],p0+20.,1e-8);
        near(x0-old0,h*1.6e-7*(p0-pressure(x0,20.))/1e-5,1e-10);
    }
    auto broken=make(true);auto p=broken.pressure_pa();bool refused=false;
    try{broken.step(.03,o);}catch(const TrialFailure&){refused=true;}
    require(refused&&broken.time_s()==0.&&broken.pressure_pa()==p&&
        static_cast<const Storage&>(broken.model(0)).x()==.7,"full-field acceptance rollback");
    std::cout<<"Full-field scaled action, singular internal block, repeated ports, nonlinear root and transactional acceptance passed\n";
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
