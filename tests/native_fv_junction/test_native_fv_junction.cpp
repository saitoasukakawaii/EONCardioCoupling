#include "../native_fixture.hpp"
#include <eoncardiocoupling/full_field.hpp>
#include <array>
#include <filesystem>
#include <locale>
#include <set>
using namespace native_fixture;
namespace fs=std::filesystem;
namespace {
constexpr std::size_t windows=16;
constexpr std::array<double,3> fixed{10400.,9700.,9400.};
Config rcr(std::size_t i){
    Config c;c.rk4=false;
    c.nodes={reservoir("port",10000./pa_per_mmhg),storage("S",10000./pa_per_mmhg,.5+.2*i),
             reservoir("fixed",fixed[i]/pa_per_mmhg)};
    c.branches={edge("prox","port","S",.3+.1*i),edge("dist","S","fixed",.7+.1*i)};
    return c;
}
Coupler make(){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 0.8, Ccfl: 0.5}
network:
  - {label: aorta, sn: 1, tn: 2, L: 0.06, M: 3, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: artery1, sn: 2, tn: 3, L: 0.08, M: 4, R0: 0.002324, E: 700000, h0: 0.0002324, Pd: 10000, outletType: external}
  - {label: artery2, sn: 2, tn: 4, L: 0.10, M: 5, R0: 0.001897, E: 700000, h0: 0.0001897, Pd: 10000, outletType: external}
)"));
    require(net->ports().size()==3,"three external Y ports");
    std::vector<std::unique_ptr<Model>> m;std::vector<Junction> j;
    const std::array<std::size_t,3> ids{1,3,4};
    for(std::size_t i=0;i<3;++i){
        require(net->ports()[i].node==ids[i],"Y port identity");
        m.push_back(std::make_unique<Cardio0DAdapter>(rcr(i),std::vector<std::string>{"port"},.0002));
        j.push_back({"Y"+std::to_string(i),{{i,0},{3,i}},10000.});
    }
    m.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    return Coupler(std::move(m),std::move(j));
}
const Cardio1DAdapter& one(const auto& c){return dynamic_cast<const Cardio1DAdapter&>(c.model(3));}
bool near(double a,double b,double tol,double rel=0.){
    return std::isfinite(a)&&std::isfinite(b)&&std::abs(a-b)<=tol+rel*std::max(std::abs(a),std::abs(b));
}
}
int main(int argc,char** argv)try{
    if(argc!=2)throw std::invalid_argument("usage: test_native_fv_junction NEW_OUTPUT");
    const fs::path dir(argv[1]);require(fs::create_directory(dir),"new evidence directory");
    std::ofstream cells(dir/"cells.csv"),faces(dir/"faces.csv"),steps(dir/"windows.csv");
    for(auto* s:{&cells,&faces,&steps}){require(bool(*s),"open evidence");s->imbue(std::locale::classic());*s<<std::setprecision(17);}
    cells<<"window,vessel,cell,t0_s,t1_s,dx,rho,ref,beta,offset,cf,a0,q0,a1,q1,accepted_a,accepted_q,pred_a,pred_q,fa_l,fq_l,fa_r,fq_r,rhs_a,rhs_q\n";
    faces<<"window,vessel,end,node,external,area,pressure,axial_flow,replay_in_m3,replay_work_j,accepted_in_m3,accepted_work_j,coupled_0d_in_m3\n";
    steps<<"window,t0_s,t1_s,cfl_s,full_newton,full_internal,volume_before_m3,volume_after_m3\n";
    auto seed=make();Options ro;ro.waveform=Waveform::held;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-6;
    for(int k=0;k<800;++k)seed.step(std::min(2e-5,.15*one(seed).network().maxDt()),ro);
    std::vector<std::unique_ptr<Model>> m;std::vector<Junction> j;
    for(std::size_t i=0;i<4;++i)m.push_back(seed.model(i).clone());
    for(std::size_t i=0;i<3;++i)j.push_back({"Y"+std::to_string(i),{{i,0},{3,i}},seed.pressure_pa()[i]});
    FullFieldCoupler full(std::move(m),std::move(j),seed.time_s());
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    std::size_t iterations=0;bool transported=false;
    for(std::size_t k=1;k<=windows;++k){
        const double t=full.time_s(),cfl=one(full).network().maxDt(),h=std::min(2e-5,.15*cfl),end=t+h;
        auto clone=one(full).network().cloneCommitted();const auto before=clone->committedFields();
        const auto saved=clone->checkpointCommitted();const double v0=clone->volume();
        const auto r=full.step(h,fo);
        require(full.time_s()==end&&r.end_s==end&&one(full).last_native_substeps()==1&&r.max_scaled_internal_residual<=fo.internal_tol,"one native full step");
        iterations+=r.newton_iterations;
        const auto accepted=one(full).network().committedFields();
        std::vector<eon::cardio1d::PortCommand> commands;
        for(std::size_t p=0;p<3;++p)commands.push_back({clone->ports()[p].node,eon::cardio1d::Control::pressure,r.pressure_pa[p]});
        if(k==1){
            auto bad=commands;bad[0].control=eon::cardio1d::Control::outflow;
            bool rejected=false;try{(void)clone->trialStepWithFvLedger(h,bad);}catch(const std::invalid_argument&){rejected=true;}
            require(rejected&&!clone->hasTrial()&&clone->checkpointCommitted()==saved,"reject unsupported observation without mutation");
        }
        const auto receipt=clone->trialStepWithFvLedger(h,commands);
        require(receipt.startTime==t&&receipt.endTime==end&&receipt.substeps==1&&receipt.fvLedger.size()==3&&receipt.ports.size()==3,"native diagnostic coverage");
        for(std::size_t p=0;p<3;++p){
            require(receipt.ports[p].node==clone->ports()[p].node,"native port order");
            require(near(-receipt.ports[p].outwardVolume,r.inward_volume_m3[3][p],1e-15),"native/accepted volume");
            require(near(-receipt.ports[p].outwardPressureWork,one(full).last_inward_pressure_work_j()[p],1e-12),"native/accepted work");
            transported=transported||std::abs(r.inward_volume_m3[3][p])>1e-14;
        }
        std::set<std::string> labels;
        for(std::size_t z=0;z<3;++z){
            const auto& f=receipt.fvLedger[z];const auto& a=accepted[z];
            const auto n=a.area.size();
            require(labels.insert(f.label).second&&f.label==a.label&&f.label==before[z].label&&!f.venous&&n>=3&&n<=5,"native vessel identity");
            require(f.areaBefore==before[z].area&&f.flowBefore==before[z].flow,"accepted predecessor identity");
            for(const auto* x:{&f.areaBefore,&f.flowBefore,&f.areaAfter,&f.flowAfter,&f.predictorArea,&f.predictorFlow,&f.rhsArea,&f.rhsMomentum,&a.area,&a.flow})
                require(x->size()==n,"native cell shape");
            require(f.faceAreaFlux.size()==n+1&&f.faceMomentumFlux.size()==n+1,"native face shape");
            for(std::size_t i=0;i<n;++i){
                require(near(f.areaAfter[i],a.area[i],1e-15,2e-8)&&near(f.flowAfter[i],a.flow[i],1e-13,2e-8),"accepted/diagnostic field parity");
                cells<<k<<','<<f.label<<','<<i<<','<<t<<','<<end<<','<<f.dx<<','<<f.rho<<','<<f.referenceArea<<','<<f.stiffness<<','<<f.pressureOffset<<','<<f.frictionCoefficient
                    <<','<<f.areaBefore[i]<<','<<f.flowBefore[i]<<','<<f.areaAfter[i]<<','<<f.flowAfter[i]<<','<<a.area[i]<<','<<a.flow[i]
                    <<','<<f.predictorArea[i]<<','<<f.predictorFlow[i]<<','<<f.faceAreaFlux[i]<<','<<f.faceMomentumFlux[i]<<','<<f.faceAreaFlux[i+1]<<','<<f.faceMomentumFlux[i+1]<<','<<f.rhsArea[i]<<','<<f.rhsMomentum[i]<<'\n';
            }
            for(bool left:{true,false}){
                const auto node=left?f.leftNode:f.rightNode;const bool external=left?f.leftExternal:f.rightExternal;
                const double area=left?f.leftArea:f.rightArea,pressure=left?f.leftPressure:f.rightPressure,q=left?f.leftFlow:f.rightFlow;
                faces<<k<<','<<f.label<<','<<(left?"in":"out")<<','<<node<<','<<int(external)<<','<<area<<','<<pressure<<','<<q<<',';
                if(external){
                    std::size_t p=0;while(p<3&&receipt.ports[p].node!=node)++p;require(p<3,"external face identity");
                    require(receipt.ports[p].fluxState.area==area&&near(receipt.ports[p].fluxState.pressure,pressure,1e-8),"external star parity");
                    faces<<-receipt.ports[p].outwardVolume<<','<<-receipt.ports[p].outwardPressureWork<<','<<r.inward_volume_m3[3][p]<<','<<one(full).last_inward_pressure_work_j()[p]<<','<<r.inward_volume_m3[p][0];
                }else faces<<",,,,";
                faces<<'\n';
            }
        }
        require(labels==std::set<std::string>{"aorta","artery1","artery2"},"complete FV vessels");
        clone->rollback();require(!clone->hasTrial()&&clone->checkpointCommitted()==saved,"diagnostic rollback");
        const auto plain=clone->trialStep(h,commands);require(plain.fvLedger.empty()&&plain.ports.size()==3&&plain.substeps==1,"ordinary observer disabled");
        for(std::size_t p=0;p<3;++p)require(plain.ports[p].outwardVolume==receipt.ports[p].outwardVolume&&plain.ports[p].outwardPressureWork==receipt.ports[p].outwardPressureWork,"ordinary observer port parity");
        clone->commit();
        const auto ordinary=clone->committedFields();
        for(std::size_t z=0;z<3;++z)require(ordinary[z].area==receipt.fvLedger[z].areaAfter&&ordinary[z].flow==receipt.fvLedger[z].flowAfter,"ordinary observer field parity");
        steps<<k<<','<<t<<','<<end<<','<<cfl<<','<<r.newton_iterations<<','<<r.max_scaled_internal_residual<<','<<v0<<','<<one(full).network().volume()<<'\n';
        cells.flush();faces.flush();steps.flush();require(bool(cells)&&bool(faces)&&bool(steps),"write evidence");
    }
    require(iterations>0&&transported,"nontrivial native Y trajectory");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
