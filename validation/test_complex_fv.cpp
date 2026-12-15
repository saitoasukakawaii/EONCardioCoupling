#include "complex_continuation/fixture.hpp"

namespace {
constexpr int windows = 8;

void observe(const auto& before, const auto& accepted, const auto& report,
             const Layout& l, double h, int window, const char* side,
             std::ostream& cells, std::ostream& faces) {
    for(std::size_t i=0;i<l.dimensions.size();++i) {
        if(l.dimensions[i]!="1d") continue;
        auto& net=*before.at(i);
        std::vector<eon::cardio1d::PortCommand> commands;
        for(std::size_t p=0;p<net.ports().size();++p) {
            const auto n=commands.size();
            for(std::size_t j=0;j<l.joints.size();++j)
                for(const auto& e:l.joints[j].ports)
                    if(e.model==i && e.port==p)
                        commands.push_back({net.ports()[p].node,eon::cardio1d::Control::pressure,report.pressure_pa.at(j)});
            require(commands.size()==n+1,"unique native command");
        }
        const auto saved=net.checkpointCommitted();
        const auto r=net.trialStepWithFvLedger(h,commands);
        require(r.startTime==report.start_s && r.endTime==report.end_s && r.substeps==1 &&
                r.fvLedger.size()==l.cells[i].size(),"native FV observation coverage");
        for(std::size_t p=0;p<commands.size();++p) {
            require(r.ports.at(p).node==net.ports()[p].node &&
                    std::abs(r.ports[p].outwardVolume+report.inward_volume_m3[i][p])<=1e-15 &&
                    std::abs(r.ports[p].outwardPressureWork+one(accepted,i).last_inward_pressure_work_j().at(p))<=1e-12,
                    "native exchange mismatch");
        }
        for(const auto& f:r.fvLedger) {
            const auto prefix=std::to_string(window)+","+side+","+std::to_string(i)+","+f.label+",";
            const auto m=l.cells[i].at(f.label);
            for(std::size_t j=0;j<m;++j)
                cells<<prefix<<j<<','<<f.areaBefore.at(j)<<','<<f.flowBefore.at(j)<<','
                     <<f.areaAfter.at(j)<<','<<f.flowAfter.at(j)<<','<<f.predictorArea.at(j)<<','<<f.predictorFlow.at(j)<<','
                     <<f.faceAreaFlux.at(j)<<','<<f.faceMomentumFlux.at(j)<<','<<f.faceAreaFlux.at(j+1)<<','
                     <<f.faceMomentumFlux.at(j+1)<<','<<f.rhsArea.at(j)<<','<<f.rhsMomentum.at(j)<<'\n';
            faces<<prefix<<"in,"<<f.leftNode<<','<<int(f.leftExternal)<<','<<f.leftArea<<','<<f.leftPressure<<','<<f.leftFlow<<'\n'
                 <<prefix<<"out,"<<f.rightNode<<','<<int(f.rightExternal)<<','<<f.rightArea<<','<<f.rightPressure<<','<<f.rightFlow<<'\n';
        }
        net.rollback();
        require(!net.hasTrial() && saved==net.checkpointCommitted(),"FV observer changed predecessor");
    }
}

auto predecessors(const auto& c,const Layout& l) {
    std::map<std::size_t,std::unique_ptr<eon::cardio1d::CoupledNetwork>> nets;
    for(std::size_t i=0;i<l.dimensions.size();++i)
        if(l.dimensions[i]=="1d") nets.emplace(i,one(c,i).network().cloneCommitted());
    return nets;
}
}

int main(int argc,char** argv)try {
    require(argc==3,"usage: test_complex_fv manifest.json NEW_OUTPUT");
    auto initial=load(YAML::LoadFile(argv[1]));
    const auto& l=initial.layout;
    Coupler reduced(std::move(initial.models),l.joints);
    Options ro;ro.waveform=Waveform::held;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    for(int k=0;k<100;++k) reduced.step(std::min(max_dt,.4*cfl(reduced,l)),ro);
    FullFieldCoupler full(copy_models(reduced,l.dimensions.size()),joints(l,reduced.pressure_pa()),reduced.time_s());
    const fs::path out(argv[2]);require(fs::create_directory(out),"new output required");
    AcceptedStateFile states(out/"accepted_states.csv",physical(full,l));
    states.row(0,0,full.time_s(),full,reduced,l);
    std::ofstream cells(out/"cells.csv"),faces(out/"faces.csv"),ports(out/"ports.csv");
    for(auto* s:{&cells,&faces,&ports}){s->imbue(std::locale::classic());*s<<std::setprecision(17);}
    cells<<"window,side,domain,vessel,j,a0,q0,a1,q1,ap,qp,al,ql,ar,qr,ra,rq\n";
    faces<<"window,side,domain,vessel,end,node,external,a,p,q\n";
    ports<<"window,side,domain,port,p,v,w\n";
    for(int k=1;k<=windows;++k) {
        const auto t=full.time_s(),h=std::min(max_dt,.4*std::min(cfl(full,l),cfl(reduced,l)));
        const auto f=predecessors(full,l),r=predecessors(reduced,l);
        const auto a=full.step(h,fo);
        const auto b=reduced.step(h,ro);
        check_report(full,a,l,t,t+h);check_report(reduced,b,l,t,t+h);
        require(a.max_scaled_internal_residual<=fo.internal_tol,"full-field convergence");
        states.row(1,k,t+h,full,reduced,l);
        auto record=[&](const auto& prev,const auto& c,const auto& report,const char* side){
            observe(prev,c,report,l,h,k,side,cells,faces);
            for(std::size_t j=0;j<l.joints.size();++j)for(const auto& e:l.joints[j].ports){
                ports<<k<<','<<side<<','<<e.model<<','<<e.port<<','<<report.pressure_pa[j]<<','
                     <<report.inward_volume_m3[e.model][e.port]<<',';
                if(l.dimensions[e.model]=="1d")ports<<one(c,e.model).last_inward_pressure_work_j().at(e.port);
                ports<<'\n';
            }
        };
        record(f,full,a,"full");record(r,reduced,b,"reduced");
    }
    states.flush();
    for(auto* s:{&cells,&faces,&ports}){s->close();require(bool(*s),"write native FV evidence");}
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
