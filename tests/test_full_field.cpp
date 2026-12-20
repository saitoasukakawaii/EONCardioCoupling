#include <eoncardiocoupling/full_field.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <eoncardiocoupling/csr_field.hpp>
#include <eoncardiocoupling/fsi_field_partition.hpp>
#include <iostream>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
using namespace eon::cardio::coupling;
namespace li=eon::cardio::coupling::linearization;
void require(bool b,const char* msg){if(!b)throw std::runtime_error(msg);}
void near(double a,double b,double tol){require(std::isfinite(a)&&std::abs(a-b)<=tol,"full-field numerical mismatch");}
class Storage final:public FullFieldModel{
    double x_,time_=0.,bias_,max_h_;bool fail_;
public:
    Storage(double x,double bias,bool fail=false,double max_h=1.):x_(x),bias_(bias),max_h_(max_h),fail_(fail){}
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
        // No factorization or inverse is needed on the dense full-field path.
        return li::make_dense_full_field_actions(std::move(b));
    }
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform& w)override{
        auto d=field_linearization(t,h,x,w);
        if(fail_||h>max_h_)throw TrialFailure("Injected acceptance failure");
        if(std::abs(d.residual[0])>1e-9)throw TrialFailure("Storage residual not converged");
        x_=x[0];time_=t+h;return d.volume;
    }
    void validate_checkpoint_time(double t)const override{if(time_!=t)throw std::invalid_argument("storage time");}
    std::string checkpoint()const override{
        std::ostringstream s;s.imbue(std::locale::classic());
        s<<std::setprecision(std::numeric_limits<double>::max_digits10)
         <<"storage-v1 "<<x_<<' '<<time_<<' '<<bias_<<' '<<max_h_<<' '<<fail_;
        return s.str();
    }
    void restore_checkpoint(const std::string& payload)override{
        std::istringstream s(payload);s.imbue(std::locale::classic());
        std::string magic;double x,t,b,m;bool f;
        if(!(s>>magic>>x>>t>>b>>m>>f)||magic!="storage-v1"||!std::isfinite(x)||
           !std::isfinite(t)||t<0.||b!=bias_||m!=max_h_||f!=fail_)
            throw std::invalid_argument("Storage checkpoint configuration");
        s>>std::ws;if(!s.eof())throw std::invalid_argument("Storage checkpoint trailing");
        x_=x;time_=t;
    }
    FullFieldErrorState accepted_error_state()const override{return {{x_},{1.}};}
    double x()const{return x_;}
};
FullFieldCoupler make(bool fail=false,double max_h=1.,bool swapped=false){
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Storage>(.7,20.));
    m.push_back(std::make_unique<Storage>(1.4,-10.,fail,max_h));
    return FullFieldCoupler(std::move(m),{{"A",{{0,0},{1,swapped?1u:0u}},180.},{"B",{{0,1},{1,swapped?0u:1u}},210.}});
}
// A backend can return an accepted exchange that agrees with each trial
// port within the receipt tolerance but violates a stricter global balance.
class ReceiptModel final:public FullFieldModel{
    double time_=0.,volume_,bias_;
public:
    enum class Fault { none, stale_clone, changed_ports, condensed_clone };
    ReceiptModel(double volume,double bias=0.,Fault fault=Fault::none):volume_(volume),bias_(bias),fault_(fault){}
    std::size_t port_count()const noexcept override{return fault_==Fault::changed_ports&&time_>0.?2:1;}
    std::unique_ptr<Model> clone()const override{
        if(fault_==Fault::condensed_clone)return std::make_unique<Resistor>(1.,0.);
        auto copy=std::make_unique<ReceiptModel>(*this);
        if(fault_==Fault::stale_clone)copy->time_+=1.;
        return copy;
    }
    Vector advance(double,double,const Vector&)override{throw std::logic_error("Condensed advance must not be used");}
    FullFieldInitial field_initial(double t,double)const override{
        validate_checkpoint_time(t);return {{0.},{1.},{1.}};
    }
    li::DomainActions field_linearization(double t,double,const Vector& x,const PressureWaveform&)const override{
        validate_checkpoint_time(t);
        return li::make_dense_actions(li::DomainBlock{{x.at(0)},{volume_},{{1.}},{{0.}},{{0.}},{{0.}}});
    }
    Vector accept_field(double t,double h,const Vector&,const PressureWaveform&)override{
        // A faulty backend may overwrite a stale clone's clock on acceptance.
        if(fault_!=Fault::stale_clone)validate_checkpoint_time(t);
        time_=t+h;return {volume_+bias_};
    }
    void validate_checkpoint_time(double t)const override{if(t!=time_)throw std::invalid_argument("Receipt clock");}
private:
    Fault fault_;
};
void test_zero_residual_guards(){
    using Fault=ReceiptModel::Fault;
    auto reject=[](Fault fault,const FullFieldOptions& options){
        std::vector<std::unique_ptr<Model>> models;
        models.push_back(std::make_unique<ReceiptModel>(1e-6));
        models.push_back(std::make_unique<ReceiptModel>(-1e-6,0.,fault));
        FullFieldCoupler c(std::move(models),{{"balanced",{{0,0},{1,0}},100.}});
        bool refused=false;
        try{c.step_with_retry(1.,.25,options);}catch(const std::logic_error&){refused=true;}
        require(refused&&c.time_s()==0.&&c.pressure_pa()==Vector{100.},
                "An initially balanced trial must still validate options and accepted clones");
        for(std::size_t i=0;i<2;++i){
            c.model(i).validate_checkpoint_time(0.);
            require(c.model(i).port_count()==1,"Rejected acceptance changed topology");
        }
    };
    reject(Fault::changed_ports,{});
    reject(Fault::stale_clone,{});
    FullFieldOptions invalid;
    invalid.linear.relative_tol=std::numeric_limits<double>::quiet_NaN();
    reject(Fault::none,invalid);
    invalid.linear={};invalid.linear.block_pc=true;
    reject(Fault::none,invalid);
    // This process does not initialize PETSc, even in PETSc-enabled builds.
    invalid.linear={};invalid.linear.method=li::FullFieldLinearSolver::petsc_fgmres;
    reject(Fault::none,invalid);
}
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
std::string checkpoint(const FullFieldCoupler& c){
    std::ostringstream s;c.save_checkpoint(s);return s.str();
}
void load(FullFieldCoupler& c,const std::string& payload){
    std::istringstream s(payload);c.load_checkpoint(s);
}
void test_restart_retry(){
    FullFieldOptions o;o.internal_tol=1e-11;o.abs_flow_tol=1e-14;
    o.pressure_scale_pa=100.;o.flow_scale_m3_s=1e-5;
    auto c=make(false,.02);
    const auto r=c.step_with_retry(.08,.01,o);
    require(r.rejected_steps==2&&r.end_s==.02&&c.time_s()==.02,
            "Retry must return exactly one accepted smaller window");
    auto direct=make(false,.02);direct.step(.02,o);
    require(checkpoint(c)==checkpoint(direct),"Rejected windows changed accepted history");
    auto fork=c.clone();
    const auto saved=checkpoint(c);
    require(checkpoint(fork)==saved,"Full-field clone differs");
    auto restarted=make(false,.02);
    load(restarted,saved);
    require(checkpoint(restarted)==saved,"Full-field restored checkpoint differs");
    c.step(.01,o);restarted.step(.01,o);fork.step(.01,o);
    require(checkpoint(c)==checkpoint(restarted)&&checkpoint(c)==checkpoint(fork),
            "Full-field restart continuation differs");
    const auto good=checkpoint(c);
    auto reject=[&](FullFieldCoupler& target,const std::string& bad){
        const auto prior=checkpoint(target);bool refused=false;
        try{load(target,bad);}catch(const std::invalid_argument&){refused=true;}
        require(refused&&checkpoint(target)==prior,"Full-field invalid restore must be transactional");
    };
    reject(c,saved+"extra");
    reject(c,saved.substr(0,saved.size()-3));
    auto wrong_clock=saved;const auto clock=wrong_clock.find("0.02");
    require(clock!=std::string::npos,"Expected checkpoint clock");
    wrong_clock.replace(clock,4,"0.03");reject(c,wrong_clock);
    auto wrong_magic=saved;wrong_magic.replace(0,12,"EONCOUPLE");
    reject(c,wrong_magic);
    auto wrong_topology=make(false,.02,true);reject(wrong_topology,saved);
    auto wrong_backend=make(false,.01);reject(wrong_backend,saved);
    require(checkpoint(c)==good,"Rejected loads corrupted live state");
    auto failure=make(true);const auto initial=checkpoint(failure);
    bool refused=false;try{failure.step_with_retry(.08,.01,o,1);}
    catch(const TrialFailure&){refused=true;}
    require(refused&&checkpoint(failure)==initial,"Exhausted retry must roll back");
    bool invalid=false;try{failure.step_with_retry(.01,.02,o);}
    catch(const std::invalid_argument&){invalid=true;}
    require(invalid&&checkpoint(failure)==initial,"Invalid retry must not change state");
    std::vector<std::unique_ptr<Model>> unsupported;
    unsupported.push_back(std::make_unique<ReceiptModel>(0.));
    unsupported.push_back(std::make_unique<ReceiptModel>(0.));
    FullFieldCoupler no_checkpoint(std::move(unsupported),{{"unsupported",{{0,0},{1,0}},100.}});
    std::ostringstream sink;bool unavailable=false;
    try{no_checkpoint.save_checkpoint(sink);}catch(const std::logic_error&){unavailable=true;}
    require(unavailable&&sink.str().empty(),"Unsupported backend must not publish partial checkpoint");

    // A one-port condensed clone can accept the payload and still lack the
    // full-field interface required by the next simultaneous solve.
    std::vector<std::unique_ptr<Model>> faulty;
    for(int i=0;i<2;++i)
        faulty.push_back(std::make_unique<ReceiptModel>(0.,0.,ReceiptModel::Fault::condensed_clone));
    FullFieldCoupler target(std::move(faulty),{{"clone",{{0,0},{1,0}},100.}});
    std::ostringstream payload;
    payload<<"EONFULLFIELD 1 0 1 2\n\"clone\" 120 2 0 0 1 0\n";
    for(int i=0;i<2;++i)payload<<std::quoted(Resistor(1.,0.).checkpoint())<<'\n';
    bool wrong_type=false;
    try{load(target,payload.str());}catch(const std::logic_error&){wrong_type=true;}
    require(wrong_type&&target.pressure_pa()==Vector{100.}&&
            dynamic_cast<const FullFieldModel*>(&target.model(0)),
            "Checkpoint restore must reject clones without full-field equations");
}
void check_linear_receipts(const FullFieldReport& r,const FullFieldOptions& o){
    require(r.linear_rhs_norms.size()==r.newton_iterations&&
            r.linear_true_residuals.size()==r.newton_iterations,"paired Newton linear receipt shape");
    for(std::size_t i=0;i<r.newton_iterations;++i){
        const double rhs=r.linear_rhs_norms[i],residual=r.linear_true_residuals[i];
        require(std::isfinite(rhs)&&rhs>=0.&&std::isfinite(residual)&&residual>=0.&&
                residual<=std::max(o.linear.absolute_tol,o.linear.relative_tol*rhs),
                "paired Newton true residual gate");
    }
}
void test_adaptive(){
    FullFieldOptions o;o.internal_tol=1e-11;o.abs_flow_tol=1e-14;
    o.pressure_scale_pa=100.;o.flow_scale_m3_s=1e-5;
    FullFieldAdaptiveOptions a;
    // Deliberately loose pressure and exchange tolerances, so the field
    // observable alone controls the accepted step.
    a.pressure_abs_pa=1e6;a.pressure_rel=0.;a.volume_abs_m3=1.;a.volume_rel=0.;
    a.field_abs_scaled=2e-5;a.field_rel=0.;
    auto c=make();const auto before=checkpoint(c);
    const auto r=c.step_adaptive(.08,.000625,o,a);
    check_linear_receipts(r,o);
    require(r.adaptive&&r.rejected_steps>0&&r.estimated_field_error<=1.&&
            r.midpoint_s>0.&&r.midpoint_s<r.end_s,"Adaptive field error gate not exercised");
    auto direct=make();auto f=direct.step(r.midpoint_s,o);
    auto g=direct.step(r.end_s-r.midpoint_s,o);
    require(checkpoint(c)==checkpoint(direct),"Adaptive commit must be the two-half trajectory");
    require(r.first_half_field_state==f.field_state&&r.field_state==g.field_state,
            "Adaptive report lost half-window field layouts");
    for(std::size_t i=0;i<r.inward_volume_m3.size();++i)
        for(std::size_t j=0;j<r.inward_volume_m3[i].size();++j)
            near(r.inward_volume_m3[i][j],f.inward_volume_m3[i][j]+g.inward_volume_m3[i][j],0.);
    auto coarse=make();const auto coarse_report=coarse.step(r.end_s,o);
    Vector rhs=coarse_report.linear_rhs_norms,residual=coarse_report.linear_true_residuals;
    for(const auto* half:{&f,&g}){
        rhs.insert(rhs.end(),half->linear_rhs_norms.begin(),half->linear_rhs_norms.end());
        residual.insert(residual.end(),half->linear_true_residuals.begin(),half->linear_true_residuals.end());
    }
    require(r.linear_rhs_norms==rhs&&r.linear_true_residuals==residual,
            "adaptive receipt ordering must be coarse, first half, second half");
    double independent=0.;
    for(std::size_t i=0;i<2;++i)
        independent=std::max(independent,std::abs(static_cast<const Storage&>(coarse.model(i)).x()-
            static_cast<const Storage&>(direct.model(i)).x())/a.field_abs_scaled);
    near(r.estimated_field_error,independent,1e-12);
    auto failure=make();a.field_abs_scaled=1e-16;a.max_retries=0;
    bool refused=false;try{failure.step_adaptive(.08,.08,o,a);}catch(const TrialFailure&){refused=true;}
    require(refused&&checkpoint(failure)==before,"Rejected adaptive window changed accepted history");
}
void test_fsi_field_partition(){
    using Group=li::FsiFieldGroup;
    const auto p=li::make_fsi_field_partition({Group::structure,Group::velocity,Group::pressure,
        Group::mesh,Group::velocity});
    li::validate_fsi_field_partition(p,5);
    require(p[0]==std::vector<std::size_t>({1,4})&&p[1]==std::vector<std::size_t>{2}&&
            p[2]==std::vector<std::size_t>{3}&&p[3]==std::vector<std::size_t>{0},
            "interleaved independent FSI row groups");
    const auto reject=[](li::FsiFieldPartition bad){
        bool refused=false;
        try{li::validate_fsi_field_partition(bad,5);}catch(const std::invalid_argument&){refused=true;}
        require(refused,"invalid FSI field partition must fail closed");
    };
    auto bad=p;bad[1].push_back(4);reject(bad);
    bad=p;bad[0]={4,1};reject(bad);
    bad=p;bad[0].push_back(5);reject(bad);
    bad=p;bad[3].clear();reject(bad);
    bad=p;bad[0].pop_back();reject(bad);
    bool refused=false;try{(void)li::make_fsi_field_partition({static_cast<Group>(4)});}
    catch(const std::invalid_argument&){refused=true;}
    require(refused,"unknown FSI field group");
    li::validate_fsi_field_partition(li::make_fsi_field_partition({Group::mesh}),1,false);
}
void test_mixed_domain_scaling(){
    // The middle domain has no internal unknowns. The last one grows the
    // state scratch again and shares the same pressure as both other ports.
    const auto a=li::make_dense_full_field_actions(
        {{0.},{0.},{{2.}},{{1.}},{{3.}},{{-1.}}});
    const auto b=li::make_dense_full_field_actions(
        {{},{0.},{},{},{{}},{{2.}}});
    const auto c=li::make_dense_full_field_actions(
        {{0.,0.},{0.},{{1.,2.},{3.,4.}},{{-1.},{2.}},{{2.,1.}},{{3.}}});
    const li::FullFieldOperator op({a,b,c},{{0},{0},{0}},1,
        {{{0.},{3.},{2.}},{{},{},{}},{{0.,0.},{2.,5.},{1.,4.}}},7.,2.);
    const Vector z{2.,-3.,4.,5.};
    const auto dx=op.correction(z);
    require(dx.state==Matrix{{6.},{},{-6.,20.}}&&dx.pressure_pa==Vector{35.},
            "Physical correction layout with a stateless domain");
    require(op.apply(z)==Vector{23.5,-1.,33.,83.},"Scaled mixed-domain action mismatch");
    const Vector overflow{2.,-3.,std::numeric_limits<double>::max(),5.};
    bool refused=false;
    try{(void)op.apply(overflow);}catch(const TrialFailure&){refused=true;}
    require(refused,"Scaled state overflow must be rejected");
}
void test_csr_field_actions(){
    const li::CsrFieldMatrix a{{0,1,1,3},{1,0,2},{2.,3.,-4.}};
    auto x=li::make_csr_full_field_actions({1.,2.,3.},{4.},a,{{5.},{6.},{7.}},{{8.,9.,10.}},{{11.}});
    require(!x.solve_A&&x.A({1.,2.,3.})==Vector({4.,0.,-9.})&&
            x.B({2.})==Vector({10.,12.,14.})&&x.C({1.,2.,3.})==Vector({56.})&&
            x.D({2.})==Vector({22.}),"CSR exact action or zero row mismatch");
    const auto rejects=[&](li::CsrFieldMatrix invalid){
        bool refused=false;
        try{(void)li::make_csr_full_field_actions({1.,2.,3.},{4.},std::move(invalid),
            {{5.},{6.},{7.}},{{8.,9.,10.}},{{11.}});}
        catch(const std::invalid_argument&){refused=true;}
        require(refused,"invalid CSR structure must fail closed");
    };
    auto bad=a;bad.row_offsets[1]=4;rejects(bad);
    bad=a;bad.column_indices[2]=0;rejects(bad);
    bad=a;bad.column_indices[0]=3;rejects(bad);
    bad=a;bad.values[0]=0.;rejects(bad);
    bad=a;bad.values[0]=std::numeric_limits<double>::quiet_NaN();rejects(bad);
    bad=a;bad.row_offsets.pop_back();rejects(bad);
    bad=a;bad.column_indices.pop_back();rejects(bad);
    bool refused=false;try{(void)x.A({1.});}catch(const std::invalid_argument&){refused=true;}
    require(refused,"CSR action must reject wrong direction length");
}
int main()try{
    test_fsi_field_partition();
    test_csr_field_actions();
    test_mixed_domain_scaling();
    test_zero_residual_guards();
    test_committed_ledger();
    test_adaptive();
    test_restart_retry();
    // A=0 (cannot condense) but the full two-by-two system is invertible.
    const li::DomainBlock singular{{-2.},{-4.},{{0.}},{{1.}},{{1.}},{{0.}}};
    const auto a=li::make_dense_full_field_actions(singular);
    const auto b=li::make_dense_full_field_actions({{},{0.},{},{},{{}},{{1.}}});
    require(!a.solve_A&&!b.solve_A,"Full-field-only actions must not factor A");
    bool singular_rejected=false;
    try{(void)li::make_dense_actions(singular);}catch(const TrialFailure&){singular_rejected=true;}
    require(singular_rejected,"Condensed dense reference must reject singular A");
    const auto lazy=li::make_dense_full_field_reference_pc_actions(singular);
    require(bool(lazy.solve_A)&&lazy.A({2.})==Vector{0.},"Lazy reference inverse must not factor during exact action");
    singular_rejected=false;
    try{(void)lazy.solve_A({1.});}catch(const TrialFailure&){singular_rejected=true;}
    require(singular_rejected&&lazy.B({3.})==Vector{3.}&&lazy.C({4.})==Vector{4.},
            "Failed optional factor must not invalidate exact full-field products");
    const auto pc_actions=li::make_dense_full_field_reference_pc_actions(
        {{0.,0.},{0.},{{4.,1.},{2.,3.}},{{1.},{2.}},{{3.,4.}},{{5.}}});
    auto xpc=pc_actions.solve_A({9.,8.});
    near(xpc[0],1.9,1e-12);near(xpc[1],1.4,1e-12);
    const auto copied_pc=pc_actions;
    require(copied_pc.solve_A({9.,8.})==xpc,"Frozen lazy inverse must be reproducible across action copies");
    bool bad_rhs=false;
    try{(void)pc_actions.solve_A({1.});}catch(const std::invalid_argument&){bad_rhs=true;}
    require(bad_rhs,"Reference PC must reject incorrect RHS shape");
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
        check_linear_receipts(r,o);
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
