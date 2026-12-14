#include "../native_fixture.hpp"
#include <array>
#include <locale>
#include <sstream>

using namespace native_fixture;
namespace {
constexpr std::size_t cells=4,windows=8;
constexpr std::array<std::size_t,4> zero_models{0,2,3,4};
Config rcr(double base,double drive){
    Config c;
    c.nodes={reservoir("port",base/pa_per_mmhg),storage("S",drive/pa_per_mmhg,.5),
        reservoir("fixed",drive/pa_per_mmhg)};
    c.branches={edge("prox","port","S",.3),edge("dist","S","fixed",.7)};
    return c;
}
Coupler make(){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: artery, sn: 1, tn: 2, L: 0.1, M: 4, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
  - {label: vein, sn: 3, tn: 4, L: 0.1, M: 4, R0: 0.005, E: 70000, h0: 0.0005, Pd: 0, Pinit: 1000, vesselType: vein, inlet: external, outletType: external}
)"));
    require(net->ports().size()==4,"multivessel port count");
    for(std::size_t j=0;j<4;++j){
        const auto& p=net->ports()[j];
        require(p.node==j+1&&p.vessel==(j<2?"artery":"vein")&&
            p.end==(j%2==0?eon::cardio1d::End::inlet:eon::cardio1d::End::outlet),"multivessel port identity");
    }
    std::vector<std::unique_ptr<Model>> m;
    auto zero_model=[&](double base,double drive){
        m.push_back(std::make_unique<Cardio0DAdapter>(rcr(base,drive),std::vector<std::string>{"port"},.001));
    };
    zero_model(10000.,10200.);
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    zero_model(10000.,9800.);zero_model(1000.,1020.);zero_model(1000.,980.);
    return Coupler(std::move(m),{{"artery_left",{{0,0},{1,0}},10000.},
        {"artery_right",{{1,1},{2,0}},10000.},{"vein_left",{{3,0},{1,2}},1000.},
        {"vein_right",{{1,3},{4,0}},1000.}});
}
const Cardio1DAdapter& one(const Coupler& c){return dynamic_cast<const Cardio1DAdapter&>(c.model(1));}
void near(double a,double b,double tol,const char* msg){
    require(std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=tol,msg);
}
void run(std::ostream& out){
    auto c=make();
    Options o;o.waveform=Waveform::held;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;o.flow_scale_m3_s=1e-6;
    std::array<std::ostringstream,2> traces;
    for(auto& s:traces){s.imbue(std::locale::classic());s<<std::setprecision(17);}
    for(std::size_t k=0;k<windows;++k){
        const double t=c.time_s(),end=t+std::min(.0001,.2*one(c).network().maxDt()),h=end-t;
        auto replay=one(c).network().cloneCommitted();
        const auto before=replay->committedFields();
        const auto saved=replay->checkpointCommitted();
        const auto report=c.step(h,o);
        require(c.time_s()==end&&one(c).last_native_substeps()==1,"multivessel matched single step");
        const auto committed=one(c).network().committedFields();
        require(before.size()==2&&committed.size()==2,"multivessel snapshot count");
        std::vector<eon::cardio1d::PortCommand> cmd;
        for(std::size_t j=0;j<4;++j)
            cmd.push_back({replay->ports()[j].node,eon::cardio1d::Control::pressure,report.pressure_pa[j]});
        // The input command order must not determine the native receipt order.
        std::reverse(cmd.begin(),cmd.end());
        if(k==0){
            auto bad=cmd;
            bad.front().control=eon::cardio1d::Control::outflow;
            bool rejected=false;
            try{(void)replay->trialStepWithFvLedger(h,bad);}
            catch(const std::invalid_argument&){rejected=true;}
            require(rejected&&!replay->hasTrial()&&replay->checkpointCommitted()==saved,
                "unsupported command must fail without accepted-state mutation");
        }
        const auto receipt=replay->trialStepWithFvLedger(h,cmd);
        require(receipt.substeps==1&&receipt.fvLedger.size()==2&&receipt.ports.size()==4,
            "multivessel receipt coverage");
        for(std::size_t j=0;j<4;++j){
            require(receipt.ports[j].node==replay->ports()[j].node,"multivessel receipt port order");
            near(-receipt.ports[j].outwardVolume,report.inward_volume_m3[1][j],1e-15,"port volume parity");
            near(-receipt.ports[j].outwardPressureWork,one(c).last_inward_pressure_work_j()[j],1e-12,"port work parity");
        }
        for(std::size_t v=0;v<2;++v){
            const auto& f=receipt.fvLedger[v];
            require(f.label==before[v].label&&f.label==committed[v].label&&
                f.label==(v?"vein":"artery")&&f.venous==bool(v),"native vessel identity and order");
            require(f.areaBefore==before[v].area&&f.flowBefore==before[v].flow,"FV predecessor parity");
            require(f.areaAfter==committed[v].area&&f.flowAfter==committed[v].flow,"FV accepted state parity");
            for(const auto* x:{&f.areaBefore,&f.flowBefore,&f.areaAfter,&f.flowAfter,&f.rhsArea,
                &f.rhsMomentum,&f.predictorArea,&f.predictorFlow})
                require(x->size()==cells,"FV cell receipt shape");
            require(f.faceAreaFlux.size()==cells+1&&f.faceMomentumFlux.size()==cells+1,"FV face receipt shape");
            auto& s=traces[v];const std::size_t j=2*v;
            for(std::size_t i=0;i<cells;++i){
                s<<f.label<<','<<k<<','<<i<<','<<t<<','<<end
                    <<','<<f.dx<<','<<f.rho<<','<<f.referenceArea<<','<<f.stiffness<<','<<f.pressureOffset<<','<<f.frictionCoefficient
                    <<','<<f.areaBefore[i]<<','<<f.flowBefore[i]<<','<<f.areaAfter[i]<<','<<f.flowAfter[i]
                    <<','<<f.predictorArea[i]<<','<<f.predictorFlow[i]
                    <<','<<f.faceAreaFlux[i]<<','<<f.faceMomentumFlux[i]<<','<<f.faceAreaFlux[i+1]<<','<<f.faceMomentumFlux[i+1]
                    <<','<<f.rhsArea[i]<<','<<f.rhsMomentum[i];
                for(std::size_t p=j;p<j+2;++p)s<<','<<receipt.ports[p].fluxState.pressure<<','<<receipt.ports[p].fluxState.area;
                for(std::size_t p=j;p<j+2;++p)s<<','<<report.inward_volume_m3[1][p];
                for(std::size_t p=j;p<j+2;++p)s<<','<<one(c).last_inward_pressure_work_j()[p];
                for(std::size_t p=j;p<j+2;++p)s<<','<<report.inward_volume_m3[zero_models[p]][0];
                s<<'\n';
            }
        }
        if(k==0){
            replay->rollback();
            require(!replay->hasTrial()&&replay->checkpointCommitted()==saved,"observer rollback across both vessels");
            const auto ordinary=replay->trialStep(h,cmd);
            require(ordinary.fvLedger.empty(),"ordinary multivessel trial allocates no ledger");
        }
        replay->commit();
        const auto after=replay->committedFields();
        require(after.size()==2,"committed replay vessel count");
        for(std::size_t v=0;v<2;++v)
            require(after[v].label==committed[v].label&&after[v].area==committed[v].area&&after[v].flow==committed[v].flow,
                "multivessel observer commit parity");
    }
    for(auto& s:traces)out<<s.str();
}
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: test_native_fv_multivessel evidence.csv");
    std::ofstream out(argv[1]);require(bool(out),"multivessel evidence open");
    out.imbue(std::locale::classic());out<<std::setprecision(17);
    out<<"mode,k,i,t0,t1,dx,rho,ref,beta,offset,cf,a0,q0,a1,q1,pred_a,pred_q,fa_l,fq_l,fa_r,fq_r,rhs_a,rhs_q,p_l,area_l,p_r,area_r,in_l,in_r,work_l,work_r,zero_l,zero_r\n";
    run(out);out.close();require(bool(out),"multivessel evidence write");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
