#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <eoncardiocoupling/reference_models.hpp>
#include <yaml-cpp/yaml.h>
#include <cmath>
#include <limits>
#include <algorithm>
#include <iostream>
#include <numeric>
#include <sstream>
using namespace eon::cardio::coupling;
void check(bool ok,const char* msg){if(!ok)throw std::runtime_error(msg);}
YAML::Node config(bool vein) {
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: tube, sn: 1, tn: 2, L: 0.1, M: 20, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, outletType: external}
)");
    if(vein){auto v=c["network"][0];v["vesselType"]="vein";v["Pd"]=0;v["Pext"]=66.661;v["Pinit"]=60.;}
    return c;
}
void exact_single_substep(bool vein){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein));
    const double p=vein?60.:10000.,delta=vein?.0001:.05;
    const double h=.15*net->maxDt();
    Cardio1DAdapter committed(std::move(net));
    // Verify on a non-rest accepted state as well as the initial state.
    committed.advance(0,h,{p+10*delta,p-10*delta});
    const double time=committed.network().time();
    const auto saved=committed.checkpoint();
    for(auto kind:{Waveform::held,Waveform::linear})for(bool flat:{false,true}){
        PressureWaveform w{{p,p},{p+10*delta,p-10*delta},kind};
        if(flat)w.end_pa=w.start_pa;
        if(kind==Waveform::held)w.start_pa=w.end_pa;
        auto trial=committed.clone();trial->advance_waveform(time,h,w);
        const auto J=trial->trial_volume_jacobian();
        check(J.size()==2&&J[0].size()==2&&J[0][0]>0&&J[1][1]>0&&J[0][1]==0.&&J[1][0]==0.,
              "native single-step characteristic tangent shape and sign");
        double worst=0.;
        for(std::size_t j=0;j<2;++j){
            auto plus=w,minus=w;plus.end_pa[j]+=delta;minus.end_pa[j]-=delta;
            if(kind==Waveform::held){plus.start_pa=plus.end_pa;minus.start_pa=minus.end_pa;}
            auto a=committed.clone(),b=committed.clone();
            auto vp=a->advance_waveform(time,h,plus),vm=b->advance_waveform(time,h,minus);
            for(std::size_t i=0;i<2;++i){
                const double fd=(vp[i]-vm[i])/(2*delta);
                const double error=std::abs(fd-J[i][j]);worst=std::max(worst,error);
                check(error<=1e-19+2e-5*std::abs(J[i][j]),"native exact characteristic vs FD");
            }
        }
        check(committed.checkpoint()==saved&&trial->clone()->trial_volume_jacobian().empty(),
              "ephemeral trial tangent must not be copied as accepted history");
        std::cout<<(vein?"vein":"artery")<<" exact single-substep "<<(kind==Waveform::held?"held":"ramp")
                 <<" FD max error "<<worst<<" m3/Pa\n";
    }
    auto many=committed.clone();
    const double multi=1.3*committed.network().maxDt();
    many->advance(time,multi,{p,p});
    check(many->trial_volume_jacobian().empty(),"subcycled native derivative must fail closed");
}
void multistep_reference(bool vein){
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein));
    const double p=vein?60.:10000.,delta=vein?.0001:.05,h=.15*net->maxDt();
    Cardio1DAdapter model(std::move(net));
    model.advance(0,h,{p+10*delta,p-10*delta});
    const auto saved=model.checkpoint();const auto t=model.network().time();
    const auto initial_fields=model.network().committedFields();
    const double window=2.2*model.network().maxDt();
    for(auto kind:{Waveform::held,Waveform::linear}){
        PressureWaveform w{{p,p},{p+10*delta,p-10*delta},kind};
        if(kind==Waveform::held)w.start_pa=w.end_pa;
        const auto r=model.window_sensitivity_reference(t,window,w,{delta,delta});
        check(r.primal_substeps>1&&r.columns.size()==2,"native multi-window reference shape");
        for(const auto& col:r.columns){
            check(col.inward_volume.size()==2&&col.fields.size()==1&&
                col.fields[0].area.size()==initial_fields[0].area.size()&&
                col.fields[0].flow.size()==initial_fields[0].flow.size(),"native state sensitivity shape");
            const double sum=std::accumulate(col.inward_volume.begin(),col.inward_volume.end(),0.);
            check(std::abs(col.inventory-sum)<=1e-15+1e-5*std::abs(sum),"differentiated native volume balance");
            check(col.exchange_difference<=1e-15+1e-2*std::max(std::abs(col.inward_volume[0]),
                std::abs(col.inward_volume[1])),"reference resolution exchange consistency");
            const auto nonzero=[](const Vector& v){return std::any_of(v.begin(),v.end(),[](double a){return a!=0.;});};
            check(nonzero(col.fields[0].area)&&nonzero(col.fields[0].flow),"full field pressure sensitivity missing");
        }
        check(model.checkpoint()==saved&&model.last_native_substeps()==1,"reference mutated accepted state");
        std::cout<<(vein?"vein":"artery")<<" multi-window reference substeps "<<r.primal_substeps
            <<", first volume derivative "<<r.columns[0].inward_volume[0]<<" m3/Pa\n";
    }
}
void single_vessel_window_tangent(bool venous,bool visco){
    // Two cells exercise an interior HLL face, state-dependent CFL and,
    // when selected, the native elastic-port viscoelastic diffusion solve.
    auto c=config(venous);c["network"][0]["M"]=2;
    if(visco){c["network"][0]["phi_visco"]=100.;c["solver"]["couplingElasticViscoPorts"]=true;}
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(c);
    Cardio1DAdapter model(std::move(net),.8,10000,true);
    const double h=.15*model.network().maxDt(),p=venous?60.:10000.,scale=venous?.001:1.;
    for(int k=0;k<5;++k)model.advance(model.network().time(),h,{p+20.*scale,p-7.*scale});
    const auto saved=model.checkpoint();const auto t=model.network().time();
    const double window=1.25*model.network().maxDt();
    PressureWaveform w{{p+25.*scale,p-11.*scale},{p+25.*scale,p-11.*scale},Waveform::held};
    auto n=model.network().cloneCommitted();
    using namespace eon::cardio1d;
    std::vector<PortCommand> commands{{n->ports()[0].node,Control::pressure,w.end_pa[0]},
                                      {n->ports()[1].node,Control::pressure,w.end_pa[1]}};
    const auto r=n->trialWindowLinearized(window,commands,.8);
    check(r.substeps>1&&r.outwardVolumeJacobian.size()==2&&r.areaSensitivity.size()==2&&
          r.flowSensitivity.size()==2,"smooth single-vessel multi-step tangent unavailable");
    n->rollback();
    const auto fd=model.window_sensitivity_reference(t,window,w,{.05*scale,.05*scale});
    auto trial=model.clone();trial->advance(t,window,w.end_pa);
    const auto J=trial->trial_volume_jacobian();
    check(J.size()==2&&fd.primal_substeps==r.substeps,"production single-vessel window tangent receipt");
    for(std::size_t j=0;j<2;++j){
        for(std::size_t i=0;i<2;++i){
            check(J[i][j]==-r.outwardVolumeJacobian[i][j],"native outward sign");
            const double ref=fd.columns[j].inward_volume[i];
            check(std::abs(J[i][j]-ref)<=1e-17+2e-3*std::abs(ref),"native multi-step exchange derivative");
        }
        const auto& f=fd.columns[j].fields[0];
        check((r.previousAreaSensitivity.size()==2)==visco,"native visco history receipt");
        for(std::size_t i=0;i<f.area.size();++i){
            check(std::abs(r.areaSensitivity[j][i]-f.area[i])<=1e-13+2e-3*std::abs(f.area[i]),"native multi-step area derivative");
            check(std::abs(r.flowSensitivity[j][i]-f.flow[i])<=1e-13+2e-3*std::abs(f.flow[i]),"native multi-step flow derivative");
            if(visco)check(std::abs(r.previousAreaSensitivity[j][i]-f.previousArea[i])<=1e-13+2e-3*std::abs(f.previousArea[i]),"native visco previous area derivative");
        }
    }
    check(model.checkpoint()==saved&&trial->clone()->trial_volume_jacobian().empty(),"single-vessel tangent transaction");
    // A resting venous state has a tied active HLL/CFL branch under
    // independent pressure perturbation; do not publish a nonsmooth tangent.
    if(venous&&!visco){
        auto vein=std::make_unique<CoupledNetwork>(config(true));
        Cardio1DAdapter resting(std::move(vein),.8,10000,true);
        resting.advance(0,1.3*resting.network().maxDt(),{60.,60.});
        check(resting.trial_volume_jacobian().empty(),"resting nonsmooth venous window must retain FD fallback");
    }
    std::cout<<"native "<<(venous?"venous":"arterial")<<(visco?" viscoelastic":" elastic")<<" "<<r.substeps
        <<" CFL steps: state, history and signed volume tangent vs centered replay passed\n";
}
void ramp_window_tangent(bool venous,bool visco){
    auto c=config(venous);c["network"][0]["M"]=2;
    if(visco){c["network"][0]["phi_visco"]=100.;c["solver"]["couplingElasticViscoPorts"]=true;}
    using namespace eon::cardio1d;
    auto net=std::make_unique<CoupledNetwork>(c);
    Cardio1DAdapter model(std::move(net),.8,10000,true);
    const double p=venous?60.:10000.,scale=venous?.001:1.,h=.15*model.network().maxDt();
    for(int k=0;k<5;++k)model.advance(model.network().time(),h,{p+20.*scale,p-7.*scale});
    const double time=model.network().time(),window=1.25*model.network().maxDt();
    const auto saved=model.checkpoint();
    for(bool flat:{false,true}){
        PressureWaveform w{{p+20.*scale,p-7.*scale},{p+25.*scale,p-11.*scale},Waveform::linear};
        if(flat)w.start_pa=w.end_pa;
        Cardio1DAdapter plain(model.network().cloneCommitted(),.8,10000,false);
        auto copy=model.clone();
        const auto v=copy->advance_waveform(time,window,w),reference=plain.advance_waveform(time,window,w);
        const auto& actual=dynamic_cast<const Cardio1DAdapter&>(*copy);
        check(actual.last_native_substeps()>1&&actual.last_native_substeps()==plain.last_native_substeps(),"ramp substep count parity");
        check(copy->checkpoint()==plain.checkpoint(),"native ramp transaction differs from legacy midpoint path");
        for(std::size_t i=0;i<2;++i)check(std::abs(v[i]-reference[i])<1e-19,"native ramp primal exchange parity");
        auto n=model.network().cloneCommitted();
        std::vector<PortCommand> commands{{n->ports()[1].node,Control::pressure,w.end_pa[1]},
                                         {n->ports()[0].node,Control::pressure,w.end_pa[0]}};
        const auto r=n->trialRampLinearized(window,commands,w.start_pa,.8);
        n->rollback();
        const auto J=copy->trial_volume_jacobian();
        check(J.size()==2&&r.outwardVolumeJacobian.size()==2&&r.outwardWorkJacobian.size()==2&&
              r.areaSensitivity.size()==2&&r.flowSensitivity.size()==2,"native ramp tangent missing");
        const auto fd=model.window_sensitivity_reference(time,window,w,{.05*scale,.05*scale});
        for(std::size_t j=0;j<2;++j){
            for(std::size_t i=0;i<2;++i){
                check(J[i][j]==-r.outwardVolumeJacobian[i][j],"native ramp derivative sign");
                const double ref=fd.columns[j].inward_volume[i],work=fd.columns[j].pressure_work[i];
                check(std::abs(J[i][j]-ref)<=1e-17+2e-3*std::abs(ref),"native ramp volume derivative");
                check(std::abs(-r.outwardWorkJacobian[i][j]-work)<=1e-13+2e-3*std::abs(work),"native ramp pressure-work derivative");
            }
            const auto& f=fd.columns[j].fields[0];
            for(std::size_t i=0;i<f.area.size();++i){
                check(std::abs(r.areaSensitivity[j][i]-f.area[i])<=1e-13+2e-3*std::abs(f.area[i]),"native ramp area derivative");
                check(std::abs(r.flowSensitivity[j][i]-f.flow[i])<=1e-13+2e-3*std::abs(f.flow[i]),"native ramp flow derivative");
                if(visco)check(std::abs(r.previousAreaSensitivity[j][i]-f.previousArea[i])<=1e-13+2e-3*std::abs(f.previousArea[i]),"native ramp history derivative");
            }
        }
        check(model.checkpoint()==saved&&copy->clone()->trial_volume_jacobian().empty(),"native ramp reference isolation");
        std::cout<<"native "<<(venous?"venous":"arterial")<<(visco?" visco":" elastic")
                 <<(flat?" flat":" linear")<<" ramp: "<<r.substeps<<" substeps, state/volume/work tangent passed\n";
    }
}
void junction_tangent(){
    using namespace eon::cardio1d;
    // Independently solve the full nonlinear 2n+1 system for a constant
    // wave-speed law. The oracle does not call the scalar head elimination.
    for(std::size_t n:{2u,3u,4u})for(bool distinctSlope:{false,true}){
        std::vector<JunctionLinearizationFace> faces(n);Vector base(2*n+1),w(n);
        double total=0.;
        for(std::size_t i=0;i<n;++i){
            const double A=.9+.1*i,c=2.+.2*i,R=.15*i,q=i+1<n?.07*(i+1):-total;
            if(i+1<n)total+=q;
            const double s=distinctSlope?c*(.93+.04*i):c;
            w[i]=q/A+s*std::log(A);
            const double H=1.1;
            faces[i]={{A,q,c,w[i],w[i],H},1.,R,A,q,c,"synthetic",End::outlet,s};
            base[i]=A;base[n+i]=q;base[2*n]=H;
        }
        auto residual=[&](const Vector& x,const Vector& wi){
            Vector r(2*n+1);
            for(std::size_t i=0;i<n;++i){
                const auto& f=faces[i];const auto& z=f.state;
                const double offset=z.head-z.waveSpeed*z.waveSpeed*std::log(z.area)+
                    f.resistance*z.outflow-.5*std::pow(z.outflow/z.area,2);
                const double a=x[i],q=x[n+i],u=q/a;
                r[i]=u+f.characteristicSlope*std::log(a)-wi[i];
                r[n+i]=offset+z.waveSpeed*z.waveSpeed*std::log(a)-f.resistance*q+.5*u*u-x[2*n];
                r[2*n]+=q;
            }
            return r;
        };
        auto root=[&](const Vector& wi){
            auto x=base;for(int k=0;k<8;++k){
                auto r=residual(x,wi);double norm=0.;for(double a:r)norm=std::max(norm,std::abs(a));
                if(norm<1e-13)return x;
                Matrix J(x.size(),Vector(x.size()));
                for(std::size_t j=0;j<x.size();++j){
                    auto lo=x,hi=x;lo[j]-=1e-6;hi[j]+=1e-6;
                    const auto l=residual(lo,wi),h=residual(hi,wi);
                    for(std::size_t i=0;i<x.size();++i)J[i][j]=(h[i]-l[i])/2e-6;
                }
                for(auto& a:r)a=-a;
                const auto dx=solveDense(J,r);
                for(std::size_t i=0;i<x.size();++i)x[i]+=dx[i];
            }
            throw std::runtime_error("independent nonlinear junction oracle failed");
        };
        const auto tangent=linearizeJunction(2,faces);
        for(std::size_t j=0;j<n;++j){
            auto lo=w,hi=w;lo[j]-=1e-5;hi[j]+=1e-5;
            const auto l=root(lo),h=root(hi);
            for(std::size_t i=0;i<n;++i){
                check(std::abs(tangent.area[i][j]-(h[i]-l[i])/2e-5)<2e-8,"implicit junction area vs nonlinear replay");
                check(std::abs(tangent.outflow[i][j]-(h[n+i]-l[n+i])/2e-5)<2e-8,"implicit junction flow vs nonlinear replay");
            }
            check(std::abs(tangent.commonHead[j]-(h[2*n]-l[2*n])/2e-5)<2e-8,"implicit junction head vs nonlinear replay");
        }
    }
    // Actual native bifurcation receipt at the accepted local root.
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.1, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: daughter1, sn: 2, tn: 3, L: 0.1, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
  - {label: daughter2, sn: 2, tn: 4, L: 0.1, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)");
    CoupledNetwork net(c);
    std::vector<PortCommand> commands;
    for(const auto& p:net.ports())commands.push_back({p.node,Control::pressure,10000.});
    const auto before=net.checkpointCommitted();const double dt=.15*net.maxDt();
    const auto r=net.trialWindowLinearized(dt,commands,.8);
    check(r.lastJunctionTangentsComplete&&r.lastJunctionTangents.size()==1,"native bifurcation tangent missing");
    const auto& j=r.lastJunctionTangents[0];
    check(j.node==2&&j.faces.size()==3&&j.area.size()==3&&j.outflow.size()==3,"native bifurcation topology");
    check(j.faces[0].vessel=="parent"&&j.faces[0].end==End::outlet,"native parent sign");
    check(j.faces[1].end==End::inlet&&j.faces[2].end==End::inlet,"native daughter signs");
    check(r.outwardVolumeJacobian.size()==3&&r.areaSensitivity.size()==3&&r.substeps==1,
          "one-step native network tangent missing");
    for(std::size_t k=0;k<3;++k)for(std::size_t l=0;l<3;++l)
        check(k==l?r.outwardVolumeJacobian[k][l]<0.:r.outwardVolumeJacobian[k][l]==0.,
              "single explicit substep has no cross-terminal derivative");
    net.rollback();check(net.checkpointCommitted()==before,"native bifurcation receipt rollback");
    std::cout<<"native junction local implicit tangent: 2/3/4-face nonlinear oracle and actual bifurcation receipt passed\n";
}
void network_window_tangent(bool ramp,int material=0){
    using namespace eon::cardio1d;
    // Asymmetric lengths, radii and endpoint pressures avoid active-CFL
    // ties. Three native vessels exercise propagation through a true
    // internal bifurcation, not three uncoupled pressure boundaries.
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5, couplingElasticViscoPorts: true}
network:
  - {label: parent, sn: 1, tn: 2, L: 0.055, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: daughter1, sn: 2, tn: 3, L: 0.085, M: 2, R0: 0.0024, E: 700000, h0: 0.0003, Pd: 10000, outletType: external, phi_visco: 100}
  - {label: daughter2, sn: 2, tn: 4, L: 0.115, M: 2, R0: 0.0021, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)");
    // material=0 original arterial fixture; 1 all veins; 2 mixed
    // artery-to-vein synthetic junction with resistance on one daughter.
    // Common baseline pressure across all faces, unlike a physiological
    // arterial-to-venous connection; this is a numerical verification only.
    if(material){
        for(std::size_t k=0;k<3;++k){
            auto v=c["network"][k];v["Pd"]=60.;
            if(material==1||k!=0){v["vesselType"]="vein";v["Pd"]=0.;
                v["Pext"]=66.661;v["Pinit"]=60.;}
        }
        if(material==2)c["network"][1]["R_proximal"]=1e6;
    }
    const double pbase=material?60.:10000.,scale=material?.001:1.;
    const Vector p0{pbase+90.*scale,pbase-20.*scale,pbase-30.*scale},
                 p1{pbase+100.*scale,pbase-25.*scale,pbase-35.*scale};
    Cardio1DAdapter model(std::make_unique<CoupledNetwork>(c),.8,10000,true);
    // Establish a nonuniform accepted state on every branch before
    // differentiating the complete window.
    for(int k=0;k<(material?32:16);++k)
        model.advance(model.network().time(),.25*model.network().maxDt(),p0);
    const auto saved=model.checkpoint();
    const auto time=model.network().time(),h=(material?4.05:3.05)*model.network().maxDt();
    PressureWaveform w{ramp?p0:p1,p1,ramp?Waveform::linear:Waveform::held};
    auto n=model.network().cloneCommitted();
    std::vector<PortCommand> commands;
    for(std::size_t k=0;k<n->ports().size();++k)
        commands.push_back({n->ports()[k].node,Control::pressure,w.end_pa[k]});
    const auto r=ramp?n->trialRampLinearized(h,commands,p0,.8):n->trialWindowLinearized(h,commands,.8);
    check(r.substeps>=3&&r.lastJunctionTangentsComplete&&r.outwardVolumeJacobian.size()==3&&
          r.outwardWorkJacobian.size()==3&&r.areaSensitivity.size()==3&&r.flowSensitivity.size()==3&&
          r.previousAreaSensitivity.size()==3,"multi-vessel network-window tangent unavailable");
    check(r.sensitivityCellOffsets==std::vector<std::size_t>({0,2,4,6})&&
          r.sensitivityPreviousAreaOffsets==std::vector<std::size_t>({0,0,2,2})&&
          r.sensitivityVessels==std::vector<std::string>({"parent","daughter1","daughter2"}),
          "network state sensitivity layout");
    n->rollback();
    const auto fd=model.window_sensitivity_reference(time,h,w,{.1*scale,.1*scale,.1*scale});
    check(fd.primal_substeps==r.substeps,"network reference schedule count");
    auto trial=model.clone();const auto exchange=trial->advance_waveform(time,h,w);
    Cardio1DAdapter plain(model.network().cloneCommitted(),.8,10000,false);
    const auto original=plain.advance_waveform(time,h,w);
    check(original==exchange&&plain.checkpoint()==trial->checkpoint(),"network tangent changed native primal");
    const auto J=trial->trial_volume_jacobian();
    check(J.size()==3,"production network tangent receipt");
    double cross=0.,maxVolumeError=0.;
    for(std::size_t j=0;j<3;++j){
        double inventory=0.;
        for(std::size_t k=0;k<3;++k){
            const double ref=fd.columns[j].inward_volume[k],work=fd.columns[j].pressure_work[k];
            check(J[k][j]==-r.outwardVolumeJacobian[k][j],"network outward/inward sign");
            const double error=std::abs(J[k][j]-ref);maxVolumeError=std::max(maxVolumeError,error);
            check(error<=1e-17+3e-3*std::abs(ref),"network cumulative volume derivative");
            check(std::abs(-r.outwardWorkJacobian[k][j]-work)<=1e-13+3e-3*std::abs(work),
                  "network cumulative work derivative");
            if(k!=j)cross=std::max(cross,std::abs(J[k][j]));
            inventory+=J[k][j];
        }
        check(std::abs(inventory-fd.columns[j].inventory)<=1e-16+3e-3*std::abs(inventory),
              "network differentiated volume conservation");
        const auto& fields=fd.columns[j].fields;
        check(fields.size()==3,"network reference vessel count");
        for(std::size_t k=0;k<fields.size();++k){
            const auto& f=fields[k];const auto off=r.sensitivityCellOffsets[k],
                prev=r.sensitivityPreviousAreaOffsets[k];
            check(f.label==r.sensitivityVessels[k],"network field label");
            for(std::size_t i=0;i<f.area.size();++i){
                check(std::abs(r.areaSensitivity[j][off+i]-f.area[i])<=1e-13+3e-3*std::abs(f.area[i]),"network area direction");
                check(std::abs(r.flowSensitivity[j][off+i]-f.flow[i])<=1e-13+3e-3*std::abs(f.flow[i]),"network flow direction");
            }
            for(std::size_t i=0;i<f.previousArea.size();++i)
                check(std::abs(r.previousAreaSensitivity[j][prev+i]-f.previousArea[i])<=1e-13+3e-3*std::abs(f.previousArea[i]),
                      "network viscoelastic history direction");
        }
    }
    check(cross>1e-17,"network tangent did not transmit a cross-port direction");
    check(model.checkpoint()==saved&&trial->clone()->trial_volume_jacobian().empty(),
          "network tangent transaction");
    std::cout<<"native "<<(material==0?"arterial":material==1?"venous":"mixed-resistive")<<" bifurcation "<<(ramp?"ramp":"held")<<" "<<r.substeps<<" CFL steps; max volume derivative error "
             <<maxVolumeError<<", max off-diagonal "<<cross<<" m3/Pa\n";
}
void complex_topology_window_tangent(bool ramp,bool venous){
    using namespace eon::cardio1d;
    // Two external inlets -> true native merging node -> connector ->
    // native trifurcation -> three external outlets. Unique cell lengths
    // and asymmetric non-rest pressure histories avoid artificial CFL ties.
    auto c=YAML::Load(R"(
blood: {rho: 1060, mu: 0.004, sigma: 0.5}
solver: {Period: 1.0, Ccfl: 0.5, couplingElasticViscoPorts: true}
network:
  - {label: inlet1, sn: 1, tn: 3, L: 0.051, M: 2, R0: 0.003, E: 700000, h0: 0.0003, Pd: 10000, inlet: external, R_distal: 1000000}
  - {label: inlet2, sn: 2, tn: 3, L: 0.067, M: 2, R0: 0.0027, E: 700000, h0: 0.0003, Pd: 10000, inlet: external}
  - {label: connector, sn: 3, tn: 4, L: 0.079, M: 2, R0: 0.0034, E: 700000, h0: 0.0003, Pd: 10000, phi_visco: 100}
  - {label: outlet1, sn: 4, tn: 5, L: 0.091, M: 2, R0: 0.0023, E: 700000, h0: 0.0003, Pd: 10000, outletType: external, R_proximal: 2000000}
  - {label: outlet2, sn: 4, tn: 6, L: 0.109, M: 2, R0: 0.0021, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
  - {label: outlet3, sn: 4, tn: 7, L: 0.123, M: 2, R0: 0.0019, E: 700000, h0: 0.0003, Pd: 10000, outletType: external}
)");
    if(venous)for(std::size_t i=0;i<6;++i){
        auto v=c["network"][i];v["vesselType"]="vein";v["Pd"]=0.;
        v["Pext"]=66.661;v["Pinit"]=60.;
    }
    const double p=venous?60.:10000.,scale=venous?.001:1.;
    const Vector start{p+70*scale,p+95*scale,p-22*scale,p-31*scale,p-40*scale};
    const Vector end{p+76*scale,p+101*scale,p-26*scale,p-35*scale,p-43*scale};
    Cardio1DAdapter model(std::make_unique<CoupledNetwork>(c),.8,10000,true);
    const auto& ports=model.network().ports();
    const std::vector<std::size_t> ids{1,2,5,6,7};
    check(ports.size()==ids.size(),"complex network external port count");
    for(std::size_t i=0;i<ids.size();++i)check(ports[i].node==ids[i],"complex network native port ordering");
    for(int k=0;k<80;++k)
        model.advance(model.network().time(),.25*model.network().maxDt(),start);
    const auto accepted=model.checkpoint();
    const double time=model.network().time(),h=8.15*model.network().maxDt();
    PressureWaveform w{ramp?start:end,end,ramp?Waveform::linear:Waveform::held};
    auto net=model.network().cloneCommitted();std::vector<PortCommand> commands;
    for(std::size_t i=0;i<ids.size();++i)commands.push_back({ids[i],Control::pressure,end[i]});
    const auto r=ramp?net->trialRampLinearized(h,commands,start,.8):net->trialWindowLinearized(h,commands,.8);
    check(r.substeps>8&&r.lastJunctionTangentsComplete&&r.lastJunctionTangents.size()==2&&
          r.outwardVolumeJacobian.size()==5&&r.outwardWorkJacobian.size()==5&&
          r.areaSensitivity.size()==5&&r.flowSensitivity.size()==5&&r.previousAreaSensitivity.size()==5,
          "complex native network tangent missing");
    const auto& merge=r.lastJunctionTangents[0];const auto& split=r.lastJunctionTangents[1];
    check(merge.node==3&&merge.faces.size()==3&&split.node==4&&split.faces.size()==4,
          "native merge/trifurcation topology");
    for(const auto* j:{&merge,&split}){
        check(std::isfinite(j->maxRelativeResidual)&&j->maxRelativeResidual<=256*std::numeric_limits<double>::epsilon(),
              "complex local implicit residual");
        const auto degree=j->faces.size();
        for(std::size_t col=0;col<degree;++col){
            double sum=0.,magnitude=0.;
            for(std::size_t row=0;row<degree;++row){sum+=j->outflow[row][col];magnitude+=std::abs(j->outflow[row][col]);}
            check(std::abs(sum)<=1e-14+1e-12*magnitude,"differentiated local junction mass conservation");
        }
    }
    check(r.sensitivityCellOffsets==std::vector<std::size_t>({0,2,4,6,8,10,12})&&
          r.sensitivityPreviousAreaOffsets==std::vector<std::size_t>({0,0,0,2,2,2,2}),
          "complex flattened state offsets");
    net->rollback();
    const auto fd=model.window_sensitivity_reference(time,h,w,Vector(5,.1*scale));
    check(fd.primal_substeps==r.substeps,"complex native schedule parity");
    Cardio1DAdapter plain(model.network().cloneCommitted(),.8,10000,false);
    auto candidate=model.clone();
    const auto reference=plain.advance_waveform(time,h,w),actual=candidate->advance_waveform(time,h,w);
    check(reference==actual&&candidate->checkpoint()==plain.checkpoint(),"complex tangent changed native primal");
    const auto J=candidate->trial_volume_jacobian();
    check(J.size()==5,"complex candidate Jacobian missing");
    double max_error=0.,cross=0.;
    for(std::size_t col=0;col<5;++col){
        check(fd.columns[col].fields.size()==6,"complex reference field count");
        double inventory=0.;
        for(std::size_t row=0;row<5;++row){
            const double ref=fd.columns[col].inward_volume[row];
            const double work=fd.columns[col].pressure_work[row];
            const double error=std::abs(J[row][col]-ref);
            max_error=std::max(max_error,error);
            check(J[row][col]==-r.outwardVolumeJacobian[row][col]&&
                  error<=1e-17+3e-3*std::abs(ref),"complex cumulative volume derivative");
            check(std::abs(-r.outwardWorkJacobian[row][col]-work)<=1e-13+3e-3*std::abs(work),
                  "complex cumulative pressure work derivative");
            inventory+=J[row][col];
            if(row>=2&&col<2)cross=std::max(cross,std::abs(ref));
        }
        check(std::abs(inventory-fd.columns[col].inventory)<=1e-16+3e-3*std::abs(inventory),
              "complex differentiated inventory balance");
        for(std::size_t k=0;k<6;++k){
            const auto& f=fd.columns[col].fields[k];const auto off=r.sensitivityCellOffsets[k],
                prev=r.sensitivityPreviousAreaOffsets[k];
            check(f.label==r.sensitivityVessels[k],"complex vessel labels");
            for(std::size_t i=0;i<f.area.size();++i){
                check(std::abs(r.areaSensitivity[col][off+i]-f.area[i])<=1e-13+3e-3*std::abs(f.area[i]),"complex area derivative");
                check(std::abs(r.flowSensitivity[col][off+i]-f.flow[i])<=1e-13+3e-3*std::abs(f.flow[i]),"complex flow derivative");
            }
            for(std::size_t i=0;i<f.previousArea.size();++i)
                check(std::abs(r.previousAreaSensitivity[col][prev+i]-f.previousArea[i])<=1e-13+3e-3*std::abs(f.previousArea[i]),
                      "complex viscoelastic history derivative");
        }
    }
    check(cross>1e-17,"complex full-window direction did not cross both native nodes");
    check(model.checkpoint()==accepted&&candidate->clone()->trial_volume_jacobian().empty(),
          "complex native tangent transaction");
    std::cout<<"native "<<(venous?"venous":"arterial")<<" merge/trifurcation "<<(ramp?"ramp":"held")
             <<": "<<r.substeps<<" substeps, max volume derivative error="<<max_error
             <<", across-node FD response="<<cross<<" m3/Pa\n";
}
void native(bool vein) {
    auto net=std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein));
    const double p=vein?60.:10000.,dp=vein?0.02:10.,v0=net->volume();
    const double h=0.2*net->maxDt();
    Cardio1DAdapter a(std::move(net));
    auto rest=a.advance(0,h,{p,p});
    check(std::abs(rest[0])+std::abs(rest[1])<1e-15,"rest exchange");
    auto ramp_clone=a.clone(),mid_clone=a.clone();
    auto& ramp=dynamic_cast<Cardio1DAdapter&>(*ramp_clone);
    auto& mid=dynamic_cast<Cardio1DAdapter&>(*mid_clone);
    auto wr=ramp.advance_waveform(h,h,{{p,p},{p+2*dp,p-2*dp},Waveform::linear});
    auto wm=mid.advance(h,h,{p+dp,p-dp});
    for(std::size_t j=0;j<wr.size();++j)
        check(std::abs(wr[j]-wm[j])<1e-17,"single CFL window ramp midpoint");
    check(std::abs(ramp.network().volume()-mid.network().volume())<1e-17,"ramp state consistency");
    auto clone=a.clone();
    auto& b=dynamic_cast<Cardio1DAdapter&>(*clone);
    auto va=a.advance(h,h,{p+dp,p-dp});
    auto vb=b.advance(h,h,{p+dp,p-dp});
    check(va==vb && a.network().volume()==b.network().volume(),"deep snapshot replay");
    check(va[0]>0&&va[1]<0,"native signs");
    check(std::abs(a.network().volume()-v0-std::accumulate(va.begin(),va.end(),0.))<1e-15,"native balance");
    // Persistent state includes all saved FV arrays, face values and clock.
    Cardio1DAdapter resumed(std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein)));
    auto payload=a.checkpoint();resumed.restore_checkpoint(payload);
    check(resumed.checkpoint()==payload,"exact native checkpoint roundtrip");
    auto field_equal=[](const Cardio1DAdapter& x,const Cardio1DAdapter& y){
        const auto a=x.network().committedFields(),b=y.network().committedFields();
        if(a.size()!=b.size())return false;
        for(std::size_t i=0;i<a.size();++i)if(a[i].label!=b[i].label||a[i].area!=b[i].area||
            a[i].flow!=b[i].flow||a[i].previousArea!=b[i].previousArea)return false;
        return true;
    };
    check(field_equal(a,resumed),"restart physical fields");
    auto original=a.clone();auto& direct=dynamic_cast<Cardio1DAdapter&>(*original);
    for(int k=0;k<5;++k){auto time=direct.network().time();
        auto x=direct.advance(time,h,{p+dp,p-dp}),y=resumed.advance(time,h,{p+dp,p-dp});
        check(x==y&&field_equal(direct,resumed)&&direct.checkpoint()==resumed.checkpoint(),"restart continuation");
    }
    const auto saved=resumed.checkpoint();bool bad=false;
    try{resumed.restore_checkpoint(payload.substr(0,payload.size()/2));}catch(const std::invalid_argument&){bad=true;}
    check(bad&&resumed.checkpoint()==saved,"truncated restart rollback");
    auto altered=config(vein);altered["network"][0]["L"]=.2;
    Cardio1DAdapter wrong(std::make_unique<eon::cardio1d::CoupledNetwork>(altered));bad=false;
    try{wrong.restore_checkpoint(payload);}catch(const std::invalid_argument&){bad=true;}
    check(bad&&wrong.network().time()==0,"changed geometry rejected");
    auto before=a.network().volume();
    b.advance(2*h,h,{p,p});
    check(a.network().time()==2*h&&a.network().volume()==before,"clone isolation");
    auto coupled_net=std::make_unique<eon::cardio1d::CoupledNetwork>(config(vein));
    std::vector<std::unique_ptr<Model>> models;
    models.push_back(std::make_unique<Cardio1DAdapter>(std::move(coupled_net)));
    models.push_back(std::make_unique<Resistor>(1e9,p+dp));
    models.push_back(std::make_unique<Resistor>(1e9,p-dp));
    Coupler c(std::move(models),{{"left",{{0,0},{1,0}},p},{"right",{{0,1},{2,0}},p}});
    Options opt;opt.abs_flow_tol=1e-14;opt.rel_flow_tol=1e-8;opt.flow_scale_m3_s=1e-7;
    opt.pressure_scale_pa=p;opt.fd_relative_step=1e-7;
    auto restarted=c.clone(),all_fd=c.clone();
    auto fdopt=opt;fdopt.analytic_jacobian=false;
    const auto exact_step=c.step(h,opt),fd_step=all_fd.step(h,fdopt);
    check(exact_step.model_trials<fd_step.model_trials,"single-step analytic trial receipt reduces evaluations");
    for(std::size_t j=0;j<2;++j){
        check(std::abs(exact_step.pressure_pa[j]-fd_step.pressure_pa[j])<1e-5,"native trial-tangent pressure parity");
        check(std::abs(exact_step.inward_volume_m3[0][j]-fd_step.inward_volume_m3[0][j])<1e-15,"native trial-tangent exchange parity");
    }
    std::cout<<(vein?"vein":"artery")<<" native single-step analytic model trials "<<exact_step.model_trials
             <<", FD "<<fd_step.model_trials<<'\n';
    double ledger=std::accumulate(exact_step.inward_volume_m3[0].begin(),exact_step.inward_volume_m3[0].end(),0.);
    for(int i=1;i<10;++i) {
        auto r=c.step(h,opt);
        for(double v:r.inward_volume_m3[0])ledger+=v;
    }
    const auto& m=dynamic_cast<const Cardio1DAdapter&>(c.model(0));
    check(std::abs(m.network().volume()-v0-ledger)<1e-15,"coupled native conservation");
    const double final_residual=m.network().volume()-v0-ledger;
    std::stringstream stream;c.save_checkpoint(stream);restarted.load_checkpoint(stream);
    auto direct_step=c.step(h,opt),restart_step=restarted.step(h,opt);
    check(direct_step.pressure_pa==restart_step.pressure_pa&&direct_step.inward_volume_m3==restart_step.inward_volume_m3,
          "full coupler native 1D restart");
    check(field_equal(dynamic_cast<const Cardio1DAdapter&>(c.model(0)),
                      dynamic_cast<const Cardio1DAdapter&>(restarted.model(0))),"coupled restart physical fields");
    std::cout<<(vein?"vein":"artery")<<" native tests passed, residual "<<final_residual<<" m3\n";
}
int main()try{exact_single_substep(false);exact_single_substep(true);multistep_reference(false);multistep_reference(true);single_vessel_window_tangent(false,false);single_vessel_window_tangent(true,false);single_vessel_window_tangent(false,true);single_vessel_window_tangent(true,true);ramp_window_tangent(false,false);ramp_window_tangent(true,false);ramp_window_tangent(false,true);ramp_window_tangent(true,true);junction_tangent();network_window_tangent(false);network_window_tangent(true);network_window_tangent(false,1);network_window_tangent(true,1);network_window_tangent(false,2);network_window_tangent(true,2);complex_topology_window_tangent(false,false);complex_topology_window_tangent(true,false);complex_topology_window_tangent(false,true);complex_topology_window_tangent(true,true);native(false);native(true);return 0;}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
