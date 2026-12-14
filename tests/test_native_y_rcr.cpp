#include "native_fixture.hpp"
#include <array>
#include <sstream>

using namespace native_fixture;
namespace {
constexpr double base_pa=10000., step_s=.00005;
constexpr std::size_t windows=64;
constexpr std::array<double,3> fixed_pa{10400.,9700.,9400.};
constexpr std::array<double,3> ep{.5,.7,.9}, r1{.3,.4,.5}, r2{.7,.8,.9};

Config rcr(std::size_t i){
    Config c;
    c.rk4=false;
    c.nodes={reservoir("port",base_pa/pa_per_mmhg),
             storage("S",base_pa/pa_per_mmhg,ep[i]),
             reservoir("fixed",fixed_pa[i]/pa_per_mmhg)};
    c.branches={edge("proximal","port","S",r1[i]),
                edge("distal","S","fixed",r2[i])};
    return c;
}
Coupler make_y(double zero_max_h=.001){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.055, M: 4, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: daughter1, sn: 2, tn: 3, L: 0.085, M: 4, R0: 0.0024, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
  - {label: daughter2, sn: 2, tn: 4, L: 0.115, M: 4, R0: 0.0021, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)"));
    require(net->ports().size()==3,"Y topology port count");
    const std::array<int,3> nodes{1,3,4};
    std::vector<std::unique_ptr<Model>> models;
    std::vector<Junction> junctions;
    for(std::size_t i=0;i<3;++i){
        require(net->ports()[i].node==nodes[i],"Y topology port order");
        models.push_back(std::make_unique<Cardio0DAdapter>(rcr(i),std::vector<std::string>{"port"},zero_max_h));
        junctions.push_back({"Y"+std::to_string(i),{{i,0},{3,i}},base_pa});
    }
    models.push_back(std::make_unique<Cardio1DAdapter>(std::move(net)));
    return Coupler(std::move(models),std::move(junctions));
}
template<class C> const Cardio0DAdapter& zero(const C& c,std::size_t i){
    return dynamic_cast<const Cardio0DAdapter&>(c.model(i));
}
template<class C> const Cardio1DAdapter& one(const C& c){
    return dynamic_cast<const Cardio1DAdapter&>(c.model(3));
}
template<class C> std::string checkpoint(const C& c){
    std::ostringstream out;c.save_checkpoint(out);return out.str();
}
void run(std::ostream& raw,Waveform mode){
    auto c=make_y();Options opts;opts.waveform=mode;
    opts.abs_flow_tol=1e-13;opts.rel_flow_tol=1e-9;opts.flow_scale_m3_s=1e-6;
    for(std::size_t k=0;k<windows;++k){
        const double t=c.time_s(),end=step_s*double(k+1);
        const double v1before=one(c).network().volume();
        const auto pbefore=c.pressure_pa();
        std::array<double,3> ps{},vs{},ext{};
        for(std::size_t i=0;i<3;++i){
            ps[i]=zero(c,i).state().p.at(1);
            vs[i]=zero(c,i).storage_change_m3();
            ext[i]=zero(c,i).other_external_inward_m3();
        }
        // Exactly one native FV substep is required by the independent
        // pressure-work oracle. This fixture does not qualify multirate work.
        require(end-t < .4*one(c).network().maxDt(),"Y qualification CFL");
        std::unique_ptr<Coupler> restored;
        if(k==windows/2){
            restored=std::make_unique<Coupler>(make_y());
            std::istringstream in(checkpoint(c));restored->load_checkpoint(in);
            require(checkpoint(*restored)==checkpoint(c),"Y restart roundtrip");
        }
        const auto result=c.step(end-t,opts);
        require(c.time_s()==end&&one(c).network().time()==end,"Y synchronized time");
        require(one(c).last_native_substeps()==1,"Y expected one native step");
        if(restored){
            const auto repeat=restored->step(end-t,opts);
            require(repeat.pressure_pa==result.pressure_pa&&
                    repeat.inward_volume_m3==result.inward_volume_m3&&
                    checkpoint(*restored)==checkpoint(c),"Y exact restart continuation");
        }
        raw<<(mode==Waveform::held?"held":"linear")<<','<<k<<','<<t<<','<<end
           <<','<<v1before<<','<<one(c).network().volume();
        for(std::size_t i=0;i<3;++i){
            const auto& z=zero(c,i);
            raw<<','<<pbefore.at(i)<<','<<result.pressure_pa.at(i)
               <<','<<ps[i]<<','<<z.state().p.at(1)
               <<','<<vs[i]<<','<<z.storage_change_m3()
               <<','<<z.other_external_inward_m3()-ext[i]
               <<','<<result.inward_volume_m3.at(i).at(0)
               <<','<<result.inward_volume_m3.at(3).at(i)
               <<','<<one(c).last_inward_pressure_work_j().at(i);
        }
        raw<<'\n';
    }
}

// A separate fixed-grid full-field test. Never use field_linearization or
// accept_field in the reference path. The original native FV trialStep and
// closed-form RCR recurrence independently reconstruct each solved substep.
void close_to(double a,double b,double abs,double rel,const char* what){
    if(!std::isfinite(a)||!std::isfinite(b)||std::abs(a-b)>abs+rel*std::max(std::abs(a),std::abs(b)))
        throw std::runtime_error(std::string(what)+": "+std::to_string(a)+" vs "+std::to_string(b));
}
double grid_end(double t,double end,std::size_t k,std::size_t n){
    return k==n?end:t+(end-t)*(double(k)/double(n));
}
void multirate(std::ostream& raw,std::ostream& ports,std::ostream& cells_raw,Waveform mode){
    const auto initial=make_y();
    const double zero_h=.30*one(initial).network().maxDt();
    auto seed=make_y(zero_h);
    // The reduced solver provides a common accepted non-rest predecessor,
    // avoiding characteristic/min-max ties at the initial zero-flow state.
    Options warm;warm.abs_flow_tol=1e-13;warm.rel_flow_tol=1e-9;warm.flow_scale_m3_s=1e-6;
    for(int k=0;k<8;++k)seed.step(.15*one(seed).network().maxDt(),warm);
    std::vector<std::unique_ptr<Model>> models;
    std::vector<Junction> junctions;
    for(std::size_t i=0;i<4;++i)models.push_back(seed.model(i).clone());
    for(std::size_t i=0;i<3;++i)junctions.push_back({"Y"+std::to_string(i),{{i,0},{3,i}},seed.pressure_pa()[i]});
    FullFieldCoupler c(std::move(models),std::move(junctions),seed.time_s());
    FullFieldOptions opts;opts.waveform=mode;
    opts.internal_tol=1e-11;opts.abs_flow_tol=1e-13;opts.rel_flow_tol=1e-9;
    opts.flow_scale_m3_s=1e-6;opts.linear.relative_tol=1e-10;opts.linear.absolute_tol=1e-13;
    const auto restart_base=c.clone();
    bool distinct=false,driven=false;
    for(std::size_t k=0;k<6;++k){
        const double t=c.time_s(),h=1.20*one(c).network().maxDt(),end=t+h;
        const auto p0=c.pressure_pa();
        auto oracle=one(c).network().cloneCommitted();
        const double old_inventory=oracle->volume();
        const double maxdt=oracle->maxDt();
        const auto n1=static_cast<std::size_t>(std::ceil((end-t)/(.65*.8*maxdt)));
        const double slack=8*std::numeric_limits<double>::epsilon()*std::max({std::abs(t),std::abs(end),zero_h});
        const auto n0=static_cast<std::size_t>(std::ceil((end-t-slack)/zero_h));
        require(n0>1&&n1>1&&n0<32&&n1<32,"Y multirate substep counts");
        distinct=distinct||n0!=n1;
        std::array<double,3> s0{},old_storage{},old_external{};
        for(std::size_t i=0;i<3;++i){
            const auto& z=zero(c,i);
            require(z.state().p.size()==3&&z.state().v.size()==3&&z.state().q.size()==2,"Y RCR layout");
            s0[i]=z.state().p[1];old_storage[i]=z.storage_change_m3();
            old_external[i]=z.other_external_inward_m3();
        }
        // A separate full-field clone must restore all accepted history.
        auto restored=restart_base.clone();
        if(k==3){
            std::istringstream in(checkpoint(c));restored.load_checkpoint(in);
            require(checkpoint(restored)==checkpoint(c),"Y full-field restart roundtrip");
        }
        const auto report=c.step(h,opts);
        require(report.newton_iterations>0&&report.field_state.size()==4&&c.time_s()==end&&
                one(c).network().time()==end&&one(c).last_native_substeps()==n1,"Y full-field accepted layout and clock");
        if(k==3){
            const auto again=restored.step(h,opts);
            require(again.pressure_pa==report.pressure_pa&&again.field_state==report.field_state&&
                    again.inward_volume_m3==report.inward_volume_m3&&checkpoint(restored)==checkpoint(c),
                    "Y full-field exact restart continuation");
        }

        // Compare all native FV intermediate cells to the independent
        // authoritative explicit step, on exactly the fixed initial-CFL grid.
        constexpr std::size_t cells=12,width=2*cells;
        require(report.field_state[3].size()==n1*width,"Y expanded FV shape");
        std::array<double,3> native_volume{},native_work{};
        double max_area=0.,max_flow=0.;
        for(std::size_t j=0;j<n1;++j){
            const double start=oracle->time(),target=grid_end(t,end,j+1,n1),dt=target-start;
            const double a=((start-t)+.5*dt)/(end-t);
            Vector p=report.pressure_pa;
            if(mode==Waveform::linear)for(std::size_t i=0;i<3;++i)p[i]=std::lerp(p0[i],p[i],a);
            std::vector<eon::cardio1d::PortCommand> commands;
            for(std::size_t i=0;i<3;++i)
                commands.push_back({oracle->ports()[i].node,eon::cardio1d::Control::pressure,p[i]});
            const auto predecessor=oracle->committedFields();
            const auto result=oracle->trialStep(dt,commands);oracle->commit();
            require(oracle->time()==target&&result.ports.size()==3,"Y oracle native step");
            for(std::size_t i=0;i<3;++i){
                require(result.ports[i].node==oracle->ports()[i].node,"Y oracle port order");
                const double v=-result.ports[i].outwardVolume,w=p[i]*v;
                close_to(-result.ports[i].outwardPressureWork,w,2e-12,1e-8,"Y native substep work quadrature");
                native_volume[i]+=v;native_work[i]+=w;
                ports<<(mode==Waveform::held?"held":"linear")<<','<<k<<','<<j<<','<<i
                     <<','<<start<<','<<target<<','<<p[i]<<','<<result.ports[i].outwardVolume
                     <<','<<result.ports[i].outwardPressureWork<<'\n';
            }
            const auto fields=oracle->committedFields();std::size_t cell=0;
            require(predecessor.size()==3&&fields.size()==3,"Y oracle vessel count");
            for(std::size_t vessel=0;vessel<fields.size();++vessel){
                const auto& f=fields[vessel];
                const auto& old=predecessor[vessel];
                require(f.area.size()==4&&old.area.size()==4&&old.flow.size()==4&&
                        f.area.size()==f.flow.size()&&cell+f.area.size()<=cells,"Y oracle fields");
                for(std::size_t i=0;i<f.area.size();++i,++cell){
                    const auto a1=report.field_state[3][j*width+cell],q1=report.field_state[3][j*width+cells+cell];
                    close_to(a1,f.area[i],1e-15,1e-8,"Y intermediate FV area");
                    close_to(q1,f.flow[i],1e-13,1e-8,"Y intermediate FV flow");
                    max_area=std::max(max_area,std::abs(a1-f.area[i]));
                    max_flow=std::max(max_flow,std::abs(q1-f.flow[i]));
                    cells_raw<<(mode==Waveform::held?"held":"linear")<<','<<k<<','<<j<<','<<vessel<<','<<i
                             <<','<<old.area[i]<<','<<old.flow[i]<<','<<f.area[i]<<','<<f.flow[i]
                             <<','<<a1<<','<<q1<<'\n';
                }
            }
            require(cell==cells,"Y oracle cell count");
        }
        const auto accepted=one(c).network().committedFields();
        std::size_t cell=0;
        for(const auto& f:accepted)for(std::size_t i=0;i<f.area.size();++i,++cell){
            require(f.area[i]==report.field_state[3][(n1-1)*width+cell]&&
                    f.flow[i]==report.field_state[3][(n1-1)*width+cells+cell],"Y committed FV is not solved field");
        }
        require(cell==cells,"Y accepted FV cell count");
        const double inventory=one(c).network().volume();
        close_to(inventory,oracle->volume(),2e-15,1e-8,"Y native replay inventory");
        close_to(inventory-old_inventory,std::accumulate(native_volume.begin(),native_volume.end(),0.),2e-15,1e-8,"Y native inventory ledger");

        // The three BE RCR recurrences run on their own right-endpoint grids.
        double global=inventory-old_inventory;
        for(std::size_t i=0;i<3;++i){
            const auto& z=zero(c,i);const auto& x=report.field_state[i];
            require(x.size()==8*n0,"Y expanded RCR shape");
            const double f=fixed_pa[i]/pa_per_mmhg,cap=1./ep[i];
            double s=s0[i],vport=0.,vexternal=0.;
            for(std::size_t j=0;j<n0;++j){
                const double dt=grid_end(t,end,j+1,n0)-grid_end(t,end,j,n0);
                const double a=mode==Waveform::held?1.:double(j+1)/double(n0);
                const double p=std::lerp(p0[i],report.pressure_pa[i],a)/pa_per_mmhg;
                s=(cap*s+dt*(p/r1[i]+f/r2[i]))/(cap+dt*(1./r1[i]+1./r2[i]));
                const double qin=(p-s)/r1[i],qout=(s-f)/r2[i];
                close_to(x[8*j],p,1e-8,1e-10,"Y intermediate RCR port pressure");
                close_to(x[8*j+1],s,1e-8,1e-10,"Y intermediate RCR storage pressure");
                close_to(x[8*j+4],20.+cap*s,1e-8,1e-10,"Y intermediate RCR storage volume");
                close_to(x[8*j+6],qin,1e-8,1e-10,"Y intermediate RCR proximal flow");
                close_to(x[8*j+7],qout,1e-8,1e-10,"Y intermediate RCR distal flow");
                vport+=dt*qin*m3_per_ml;vexternal-=dt*qout*m3_per_ml;
            }
            const double q0=report.inward_volume_m3.at(i).at(0),q1=report.inward_volume_m3.at(3).at(i);
            const double ext=z.other_external_inward_m3()-old_external[i],delta=z.storage_change_m3()-old_storage[i];
            const double work=one(c).last_inward_pressure_work_j().at(i);
            close_to(z.state().p[1],s,1e-8,1e-10,"Y accepted RCR pressure");
            close_to(q0,vport,2e-15,1e-8,"Y integrated RCR port volume");
            close_to(ext,vexternal,2e-15,1e-8,"Y integrated RCR reservoir volume");
            close_to(q1,native_volume[i],2e-15,1e-8,"Y integrated FV port volume");
            close_to(work,native_work[i],2e-12,1e-8,"Y integrated FV pressure work");
            close_to(delta,q0+ext,2e-15,1e-8,"Y RCR domain ledger");
            close_to(q0+q1,0.,1e-15,0.,"Y full-field junction ledger");
            global+=delta-ext;driven=driven||std::abs(q1)>1e-13;
            raw<<(mode==Waveform::held?"held":"linear")<<','<<k<<','<<i<<','<<t<<','<<end
               <<','<<n0<<','<<n1<<','<<zero_h<<','<<maxdt<<','<<p0[i]<<','<<report.pressure_pa[i]
               <<','<<s0[i]<<','<<z.state().p[1]<<','<<delta<<','<<ext<<','<<q0<<','<<q1
               <<','<<work<<','<<native_volume[i]<<','<<native_work[i]<<','<<old_inventory<<','<<inventory
               <<','<<max_area<<','<<max_flow<<'\n';
        }
        close_to(global,0.,2e-13,0.,"Y full-field global inventory ledger");
    }
    require(distinct&&driven,"Y multirate must exercise different grids and nonzero exchange");
}

}
int main(int argc,char** argv)try{
    if(argc==3&&std::string(argv[1])=="--multirate"){
        std::ofstream out(argv[2]);require(bool(out),"Y multirate evidence open");
        out<<std::setprecision(17)<<"mode,k,port,t0,t1,n0,n1,max_h0,max_dt1,p0,p1,s0,s1,storage_delta,external,q0d,q1d,work,ref_q1d,ref_work,v1_before,v1_after,max_area_error,max_flow_error\n";
        const std::string path=argv[2];
        std::ofstream ports(path+".ports.csv"),cells(path+".cells.csv");
        require(bool(ports)&&bool(cells),"Y multirate raw evidence open");
        ports<<std::setprecision(17)<<"mode,k,step,port,t0,t1,pressure_pa,outward_volume_m3,outward_work_j\n";
        cells<<std::setprecision(17)<<"mode,k,step,vessel,cell,area_before,flow_before,area_after,flow_after,solved_area,solved_flow\n";
        multirate(out,ports,cells,Waveform::held);multirate(out,ports,cells,Waveform::linear);
        out.close();ports.close();cells.close();
        require(bool(out)&&bool(ports)&&bool(cells),"Y multirate evidence write");return 0;
    }
    if(argc!=2)throw std::invalid_argument("usage: test_native_y_rcr [--multirate] evidence.csv");
    std::ofstream out(argv[1]);require(bool(out),"Y evidence open");
    out<<std::setprecision(17)<<"mode,k,t0,t1,v1_before,v1_after";
    for(std::size_t i=0;i<3;++i)
        for(auto name:{"p0","p1","s0","s1","v0","v1","external","q0d","q1d","work"})
            out<<','<<name<<'_'<<i;
    out<<'\n';
    run(out,Waveform::held);run(out,Waveform::linear);
    out.close();require(bool(out),"Y evidence write");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
