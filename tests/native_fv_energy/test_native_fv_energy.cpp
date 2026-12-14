#include "../native_fixture.hpp"
#include <array>
#include <locale>

using namespace native_fixture;
namespace {
constexpr std::size_t cells=4,windows=8;
Config rcr(double base,double drive){
    Config c;
    c.nodes={reservoir("port",base/pa_per_mmhg),storage("S",drive/pa_per_mmhg,.5),
        reservoir("fixed",drive/pa_per_mmhg)};
    c.branches={edge("prox","port","S",.3),edge("dist","S","fixed",.7)};
    return c;
}
Coupler make(bool vein){
    auto cfg=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.1, M: 4, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    if(vein){
        auto v=cfg["network"][0];v["R0"]=.005;v["E"]=70000.;v["h0"]=.0005;
        v["Pd"]=0.;v["Pinit"]=1000.;v["vesselType"]="vein";
    }
    const double base=vein?1000.:10000.,delta=vein?20.:200.;
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(cfg);
    require(net->ports().size()==2&&net->ports()[0].node==1&&net->ports()[1].node==2,"FV ledger port order");
    std::vector<std::unique_ptr<Model>> m;
    m.push_back(std::make_unique<Cardio0DAdapter>(rcr(base,base+delta),std::vector<std::string>{"port"},.001));
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    m.push_back(std::make_unique<Cardio0DAdapter>(rcr(base,base-delta),std::vector<std::string>{"port"},.001));
    return Coupler(std::move(m),{{"left",{{0,0},{1,0}},base},{"right",{{1,1},{2,0}},base}});
}
const Cardio1DAdapter& one(const Coupler& c){return dynamic_cast<const Cardio1DAdapter&>(c.model(1));}
void near(double a,double b,double abs,const char* msg){
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>abs)throw std::runtime_error(msg);
}
void run(std::ostream& out,bool vein){
    auto c=make(vein);
    Options o;o.waveform=Waveform::held;o.abs_flow_tol=1e-13;o.rel_flow_tol=1e-9;o.flow_scale_m3_s=1e-6;
    for(std::size_t k=0;k<windows;++k){
        const double t=c.time_s(),end=t+std::min(.0001,.2*one(c).network().maxDt()),h=end-t;
        auto replay=one(c).network().cloneCommitted();
        const auto before=replay->committedFields();
        const auto report=c.step(h,o);
        require(c.time_s()==end&&one(c).last_native_substeps()==1,"FV ledger matched single substep");
        std::vector<eon::cardio1d::PortCommand> cmd;
        for(std::size_t j=0;j<2;++j)cmd.push_back({replay->ports()[j].node,eon::cardio1d::Control::pressure,report.pressure_pa[j]});
        const auto saved=replay->checkpointCommitted();
        const auto receipt=replay->trialStepWithFvLedger(h,cmd);
        require(receipt.substeps==1&&receipt.fvLedger.size()==1&&receipt.ports.size()==2,"FV receipt shape");
        const auto& f=receipt.fvLedger[0];
        require(f.venous==vein&&f.areaBefore==before[0].area&&f.flowBefore==before[0].flow,"FV receipt predecessor");
        const auto committed=one(c).network().committedFields();
        require(committed.size()==1&&f.areaAfter==committed[0].area&&f.flowAfter==committed[0].flow,
            "diagnostic replay must match actual coupled commit");
        for(const auto* x:{&f.areaBefore,&f.flowBefore,&f.areaAfter,&f.flowAfter,&f.rhsArea,&f.rhsMomentum,&f.predictorArea,&f.predictorFlow})
            require(x->size()==cells,"FV receipt cell count");
        require(f.faceAreaFlux.size()==cells+1&&f.faceMomentumFlux.size()==cells+1,"FV receipt face count");
        for(std::size_t j=0;j<2;++j){
            near(-receipt.ports[j].outwardVolume,report.inward_volume_m3[1][j],1e-15,"FV port volume parity");
            near(-receipt.ports[j].outwardPressureWork,one(c).last_inward_pressure_work_j()[j],1e-12,"FV port work parity");
        }
        // One explicit rollback check of the optional observer. Ordinary trials
        // return no diagnostic payload and must preserve the native trajectory.
        if(k==0){
            replay->rollback();
            require(replay->checkpointCommitted()==saved,"FV observer rollback");
            const auto ordinary=replay->trialStep(h,cmd);
            require(ordinary.fvLedger.empty(),"ordinary trial must not allocate ledger");
        }
        replay->commit();
        const auto fields=replay->committedFields();
        require(fields[0].area==committed[0].area&&fields[0].flow==committed[0].flow,"FV observer commit parity");
        for(std::size_t i=0;i<cells;++i){
            out<<(vein?"vein":"artery")<<','<<k<<','<<i<<','<<t<<','<<end
               <<','<<f.dx<<','<<f.rho<<','<<f.referenceArea<<','<<f.stiffness<<','<<f.pressureOffset<<','<<f.frictionCoefficient
               <<','<<f.areaBefore[i]<<','<<f.flowBefore[i]<<','<<f.areaAfter[i]<<','<<f.flowAfter[i]
               <<','<<f.predictorArea[i]<<','<<f.predictorFlow[i]
               <<','<<f.faceAreaFlux[i]<<','<<f.faceMomentumFlux[i]<<','<<f.faceAreaFlux[i+1]<<','<<f.faceMomentumFlux[i+1]
               <<','<<f.rhsArea[i]<<','<<f.rhsMomentum[i];
            for(const auto& p:receipt.ports)out<<','<<p.fluxState.pressure<<','<<p.fluxState.area;
            for(double v:report.inward_volume_m3[1])out<<','<<v;
            for(double v:one(c).last_inward_pressure_work_j())out<<','<<v;
            out<<','<<report.inward_volume_m3[0][0]<<','<<report.inward_volume_m3[2][0]<<'\n';
        }
    }
}
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: test_native_fv_energy evidence.csv");
    std::ofstream out(argv[1]);require(bool(out),"FV evidence open");
    out.imbue(std::locale::classic());out<<std::setprecision(17);
    out<<"mode,k,i,t0,t1,dx,rho,ref,beta,offset,cf,a0,q0,a1,q1,pred_a,pred_q,fa_l,fq_l,fa_r,fq_r,rhs_a,rhs_q,p_l,area_l,p_r,area_r,in_l,in_r,work_l,work_r,zero_l,zero_r\n";
    run(out,false);run(out,true);
    out.close();require(bool(out),"FV evidence write");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
