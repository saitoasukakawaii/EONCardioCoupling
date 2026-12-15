#include "complex_continuation/fixture.hpp"
int main(int argc,char** argv)try{
    if(argc!=4)throw std::invalid_argument("usage: test_native_complex_continuation manifest.json accepted.chk NEW_OUTPUT");
    const auto doc=YAML::LoadFile(argv[1]);auto initial=load(doc);const auto& l=initial.layout;
    std::size_t cells=0;for(const auto& d:l.cells)for(const auto& v:d)cells+=v.second;
    require(cells==29,"registered 29-cell fixture");
    std::ifstream input(argv[2],std::ios::binary);require(bool(input),"open retained checkpoint");
    std::ostringstream bytes;bytes<<input.rdbuf();require(!input.bad()&&bool(bytes),"read retained checkpoint");
    const auto seed=bytes.str();require(!seed.empty(),"empty retained checkpoint");
    FullFieldCoupler full=restore(doc,seed);
    Coupler reduced(copy_models(full,l.dimensions.size()),joints(l,full.pressure_pa()),full.time_s());
    const auto fz=physical(full,l),rz=physical(reduced,l);
    require(fz.names==rz.names&&fz.values==rz.values&&full.pressure_pa()==reduced.pressure_pa(),"common restored seed");
    const double origin=full.time_s(),v0=inventory(full,l);
    const fs::path out(argv[3]);require(fs::create_directory(out),"new continuation evidence directory");
    save(out/"seed-roundtrip.chk",serialized(full));
    Options ro;ro.waveform=Waveform::held;ro.abs_flow_tol=1e-13;ro.rel_flow_tol=1e-9;ro.flow_scale_m3_s=1e-5;
    FullFieldOptions fo;fo.waveform=Waveform::held;fo.abs_flow_tol=ro.abs_flow_tol;fo.rel_flow_tol=ro.rel_flow_tol;
    fo.flow_scale_m3_s=ro.flow_scale_m3_s;fo.internal_tol=1e-11;fo.linear.relative_tol=1e-10;fo.linear.absolute_tol=1e-13;
    PhaseFile ff(out/"full.csv",full,l,fz),rr(out/"reduced.csv",reduced,l,rz),rf(out/"replay.csv",full,l,fz);
    ff.row(0,origin,origin,full,l,volumes(full,l));rr.row(0,origin,origin,reduced,l,volumes(reduced,l));
    AcceptedStateFile accepted(out/"accepted_states.csv",fz);
    accepted.row(0,0,origin,full,reduced,l);accepted.flush();
    std::ofstream steps(out/"windows.csv"),ports(out/"ports.csv"),domains(out/"domains.csv");
    for(auto* s:{&steps,&ports,&domains}){require(bool(*s),"open raw evidence");s->imbue(std::locale::classic());*s<<std::setprecision(17);}
    steps<<"phase,window,t0_s,t1_s,cfl_full_s,cfl_reduced_s,full_newton,reduced_newton,full_internal,replayed\n";
    ports<<"phase,window,junction,domain,port,p_full_pa,p_reduced_pa,v_full_m3,v_reduced_m3,work_full_j,work_reduced_j\n";
    domains<<"phase,window,domain,substeps_full,substeps_reduced,substeps_replay,volume_full_before_m3,volume_full_after_m3,volume_reduced_before_m3,volume_reduced_after_m3,external_full_m3,external_reduced_m3\n";
    std::unique_ptr<FullFieldCoupler> replay;
    for(std::size_t p=1;p<=phases;++p){
        const double start=full.time_s(),stop=origin+period*(double(p)/phases);
        auto vf=volumes(full,l),vr=volumes(reduced,l),vp=volumes(full,l);
        std::size_t n=0;
        while(full.time_s()<stop){
            require(++n<=phase_step_budget,"paired phase budget");
            const double t=full.time_s(),cf=cfl(full,l),cr=cfl(reduced,l);
            require(t==reduced.time_s()&&(!replay||replay->time_s()==t),"paired clock before step");
            if(replay)require(cfl(*replay,l)==cf,"restored CFL changed");
            const double h=interval(t,stop,std::min(max_dt,.4*std::min(cf,cr))),target=t+h;
            Vector bf,br,ef,er;
            for(std::size_t i=0;i<l.dimensions.size();++i){
                bf.push_back(domain_volume(full,l,i));br.push_back(domain_volume(reduced,l,i));
                ef.push_back(external(full,l,i));er.push_back(external(reduced,l,i));
            }
            const auto a=full.step(h,fo);const auto b=reduced.step(h,ro);
            check_report(full,a,l,t,target);check_report(reduced,b,l,t,target);
            require(a.max_scaled_internal_residual<=fo.internal_tol,"full internal convergence");
            add(vf,a.inward_volume_m3);add(vr,b.inward_volume_m3);
            if(replay){
                const auto d=replay->step(h,fo);check_report(*replay,d,l,t,target);
                require(a.pressure_pa==d.pressure_pa&&a.inward_volume_m3==d.inward_volume_m3&&
                        a.field_state==d.field_state&&a.newton_iterations==d.newton_iterations&&
                        a.max_scaled_internal_residual==d.max_scaled_internal_residual&&
                        physical(full,l).values==physical(*replay,l).values,"nonexact restored accepted step");
                add(vp,d.inward_volume_m3);
            }
            accepted.row(p,n,target,full,reduced,l);
            steps<<p<<','<<n<<','<<t<<','<<target<<','<<cf<<','<<cr<<','<<a.newton_iterations<<','
                 <<b.newton_iterations<<','<<a.max_scaled_internal_residual<<','<<int(bool(replay))<<'\n';
            for(std::size_t i=0;i<l.dimensions.size();++i){
                domains<<p<<','<<n<<','<<i<<','<<substeps(full,l,i)<<','<<substeps(reduced,l,i)<<','
                       <<(replay?substeps(*replay,l,i):0)<<','<<bf[i]<<','<<domain_volume(full,l,i)<<','
                       <<br[i]<<','<<domain_volume(reduced,l,i)<<','<<external(full,l,i)-ef[i]<<','
                       <<external(reduced,l,i)-er[i]<<'\n';
            }
            for(std::size_t j=0;j<l.joints.size();++j)for(const auto& e:l.joints[j].ports){
                ports<<p<<','<<n<<','<<l.joints[j].name<<','<<e.model<<','<<e.port<<','
                     <<a.pressure_pa[j]<<','<<b.pressure_pa[j]<<','<<a.inward_volume_m3[e.model][e.port]<<','
                     <<b.inward_volume_m3[e.model][e.port]<<',';
                if(l.dimensions[e.model]=="1d"){
                    const auto wf=one(full,e.model).last_inward_pressure_work_j().at(e.port);
                    if(replay)require(wf==one(*replay,e.model).last_inward_pressure_work_j().at(e.port),"restored work changed");
                    ports<<wf<<','<<one(reduced,e.model).last_inward_pressure_work_j().at(e.port);
                }else ports<<',';
                ports<<'\n';
            }
        }
        require(full.time_s()==stop&&reduced.time_s()==stop,"exact phase completion");
        ff.row(p,start,stop,full,l,vf);rr.row(p,start,stop,reduced,l,vr);
        if(replay)rf.row(p,start,stop,*replay,l,vp);
        if(p==mid_phase){
            const auto mid=serialized(full);save(out/"mid.chk",mid);
            replay=std::make_unique<FullFieldCoupler>(restore(doc,mid));save(out/"mid-restored.chk",serialized(*replay));
            require(physical(full,l).values==physical(*replay,l).values&&full.pressure_pa()==replay->pressure_pa(),"midpoint restored state");
            // A midpoint sample with zero transport placeholders; subsequent
            // rows are a real second-half replay on the identical time grid.
            rf.row(0,stop,stop,*replay,l,volumes(*replay,l));
        }
        accepted.flush();steps.flush();ports.flush();domains.flush();require(bool(steps)&&bool(ports)&&bool(domains),"write raw ledger");
        std::cout<<"completed paired phase "<<p<<"/"<<phases<<", accepted windows "<<n<<std::endl;
    }
    require(replay&&serialized(full)==serialized(*replay),"nonexact final checkpoint after mid-beat restart");
    require(std::abs(inventory(full,l)-v0)<=1e-9&&std::abs(inventory(reduced,l)-v0)<=1e-9,"whole-beat inventory");
    save(out/"full-final.chk",serialized(full));save(out/"replay-final.chk",serialized(*replay));
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}

