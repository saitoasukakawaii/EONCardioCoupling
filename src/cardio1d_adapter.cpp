#include <eoncardiocoupling/cardio1d_adapter.hpp>
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <utility>
#include <iomanip>
#include <locale>
#include <sstream>

namespace eon::cardio::coupling {
namespace {
// Upstream releases with native committed-state APIs need not contain the
// optional MONO held-window tangent overlay. Preserve the ordinary primal
// path and reject an explicit unsupported opt-in, rather than silently
// claiming an analytic multi-step derivative.
template<class Net> constexpr bool has_held_tangent = requires(Net& n,
    double h,const std::vector<eon::cardio1d::PortCommand>& commands,
    double cfl,std::size_t steps) {
    n.trialWindowLinearized(h,commands,cfl,steps).outwardVolumeJacobian;
};
template<class Net> constexpr bool has_ramp_tangent = requires(Net& n,
    double h,const std::vector<eon::cardio1d::PortCommand>& commands,
    const Vector& start,double cfl,std::size_t steps) {
    n.trialRampLinearized(h,commands,start,cfl,steps).outwardVolumeJacobian;
};
template<class Net> auto native_ramp(Net& net,double h,
    const std::vector<eon::cardio1d::PortCommand>& commands,const Vector& start,
    double cfl,std::size_t steps) -> decltype(net.trialWindow(h,commands,cfl,steps)) {
    if constexpr(has_ramp_tangent<Net>)return net.trialRampLinearized(h,commands,start,cfl,steps);
    else throw std::invalid_argument("Native 1D ramp tangent API unavailable");
}
template<class Net> auto native_window(Net& net,double h,
    const std::vector<eon::cardio1d::PortCommand>& commands,double cfl,
    std::size_t steps,bool tangent) {
    if constexpr(has_held_tangent<Net>){
        if(tangent)return net.trialWindowLinearized(h,commands,cfl,steps);
    }else if(tangent)throw std::invalid_argument("Native 1D held-window tangent API unavailable");
    return net.trialWindow(h,commands,cfl,steps);
}
template<class Result> Matrix native_volume_jacobian(const Result& r) {
    if constexpr(requires {r.outwardVolumeJacobian;})return r.outwardVolumeJacobian;
    return {};
}
}
Cardio1DAdapter::Cardio1DAdapter(std::unique_ptr<eon::cardio1d::CoupledNetwork> net,
    double cfl,std::size_t max_substeps,bool window_tangent):net_(std::move(net)),cfl_(cfl),max_substeps_(max_substeps),window_tangent_(window_tangent) {
    if(!net_||net_->hasTrial()||net_->ports().empty()||!std::isfinite(cfl_)||cfl_<=0||cfl_>1||!max_substeps_)
        throw std::invalid_argument("Invalid native 1D adapter");
    if(window_tangent_&&(!has_held_tangent<eon::cardio1d::CoupledNetwork>||!has_ramp_tangent<eon::cardio1d::CoupledNetwork>))
        throw std::invalid_argument("Native 1D window tangent APIs unavailable");
}
std::size_t Cardio1DAdapter::port_count() const noexcept{return net_->ports().size();}
std::unique_ptr<Model> Cardio1DAdapter::clone() const {
    auto result=std::make_unique<Cardio1DAdapter>(net_->cloneCommitted(),cfl_,max_substeps_,window_tangent_);
    result->last_work_=last_work_;return result;
}
std::string Cardio1DAdapter::checkpoint() const {
    std::ostringstream out;out.imbue(std::locale::classic());
    out<<std::setprecision(std::numeric_limits<double>::max_digits10)
       <<"CARDIO1D 1 "<<cfl_<<' '<<max_substeps_<<' '<<last_work_.size()<<' ';
    for(double x:last_work_){if(!std::isfinite(x))throw std::runtime_error("Nonfinite port work");out<<x<<' ';}
    out<<std::quoted(net_->checkpointCommitted());
    return out.str();
}
void Cardio1DAdapter::restore_checkpoint(const std::string& data) {
    std::istringstream in(data);in.imbue(std::locale::classic());
    std::string tag,payload;int version=0;double cfl=0;std::size_t max_steps=0,n=0;
    if(!(in>>tag>>version>>cfl>>max_steps>>n)||tag!="CARDIO1D"||version!=1||
       cfl!=cfl_||max_steps!=max_substeps_||(n!=0&&n!=port_count()))
        throw std::invalid_argument("Incompatible 1D adapter checkpoint");
    Vector work(n);for(double& x:work)if(!(in>>x)||!std::isfinite(x))throw std::invalid_argument("Invalid port work");
    if(!(in>>std::quoted(payload)))throw std::invalid_argument("Missing native 1D checkpoint");
    in>>std::ws;if(!in.eof())throw std::invalid_argument("Trailing adapter checkpoint data");
    auto next=net_->cloneCommitted();next->restoreCommitted(payload);
    if((next->time()==0&&n!=0)||(next->time()>0&&n!=port_count()))throw std::invalid_argument("Checkpoint port history mismatch");
    net_.swap(next);last_work_.swap(work);trial_jacobian_.clear();last_substeps_=0;
}
void Cardio1DAdapter::validate_checkpoint_time(double t) const {
    if(net_->time()!=t)throw std::invalid_argument("1D checkpoint clock differs from coupling clock");
}
Vector Cardio1DAdapter::advance_waveform(double t,double h,const PressureWaveform& w) {
    const double end=t+h;
    if((w.kind!=Waveform::held&&w.kind!=Waveform::linear)||
       (w.kind==Waveform::held&&w.start_pa!=w.end_pa)||
       w.start_pa.size()!=port_count()||w.end_pa.size()!=port_count()||
       !std::isfinite(t)||t!=net_->time()||!std::isfinite(h)||h<=0||!std::isfinite(end)||end<=t)
        throw std::invalid_argument("Invalid 1D pressure waveform interval");
    for(const auto* v:{&w.start_pa,&w.end_pa})for(double p:*v)if(!std::isfinite(p))throw TrialFailure("Nonfinite 1D waveform");
    if(w.kind==Waveform::held)return advance(t,h,w.end_pa);
    if(window_tangent_)return advance_linearized_ramp(t,h,w);
    // Always use the same midpoint waveform grid, even at a flat ramp:
    // collapsing a flat ramp to held would change the derivative/schedule
    // discontinuously under an arbitrarily small endpoint perturbation.
    auto candidate=std::make_unique<Cardio1DAdapter>(net_->cloneCommitted(),cfl_,max_substeps_);
    Vector volume(port_count()),work(port_count());Matrix tangent;std::size_t native_steps=0;
    for(std::size_t k=0;candidate->network().time()<end;++k){
        if(k>=max_substeps_)throw TrialFailure("1D waveform subwindow limit");
        const double start=candidate->network().time(),limit=.9*cfl_*candidate->network().maxDt();
        if(!std::isfinite(limit)||limit<=0)throw TrialFailure("Invalid 1D waveform CFL");
        const double target=end-start<=limit?end:start+limit,dt=target-start;
        if(!(dt>0)||target>end)throw TrialFailure("Unrepresentable 1D waveform subwindow");
        const double a=((start-t)+.5*dt)/(end-t);
        Vector p(port_count());
        for(std::size_t j=0;j<p.size();++j)p[j]=std::lerp(w.start_pa[j],w.end_pa[j],a);
        auto v=candidate->advance(start,dt,p);
        if(candidate->last_substeps_>max_substeps_-native_steps)throw TrialFailure("1D total waveform native substep limit");
        native_steps+=candidate->last_substeps_;
        if(k==0&&target==end){
            tangent=candidate->trial_volume_jacobian();
            for(auto& row:tangent)for(double& x:row)x*=a;
        }else tangent.clear();
        for(std::size_t j=0;j<p.size();++j){
            volume[j]+=v[j];work[j]+=candidate->last_inward_pressure_work_j()[j];
            if(!std::isfinite(volume[j])||!std::isfinite(work[j]))throw TrialFailure("Nonfinite ramp exchange");
        }
        if(candidate->network().time()!=target)throw TrialFailure("1D waveform clock mismatch");
    }
    net_.swap(candidate->net_);last_work_.swap(work);trial_jacobian_.swap(tangent);last_substeps_=native_steps;return volume;
}
Vector Cardio1DAdapter::advance_linearized_ramp(double t,double h,const PressureWaveform& w){
    const auto n=port_count();std::vector<eon::cardio1d::PortCommand> commands;
    commands.reserve(n);
    for(std::size_t i=0;i<n;++i)
        commands.push_back({net_->ports()[i].node,eon::cardio1d::Control::pressure,w.end_pa[i]});
    Vector v(n),work(n);Matrix tangent;
    try{
        const auto r=native_ramp(*net_,h,commands,w.start_pa,cfl_,max_substeps_);
        if(r.startTime!=t||r.endTime!=t+h||r.volumeBefore!=net_->volume()||r.ports.size()!=n||!r.substeps)
            throw std::logic_error("Native 1D ramp contract mismatch");
        if(!std::isfinite(r.volumeAfter)||r.volumeAfter<=0.||!std::isfinite(r.volumeResidual))
            throw TrialFailure("Invalid native ramp inventory");
        for(std::size_t i=0;i<n;++i){
            const auto& p=r.ports[i];
            if(p.node!=net_->ports()[i].node)throw std::logic_error("Native ramp port ordering changed");
            v[i]=-p.outwardVolume;work[i]=-p.outwardPressureWork;
            if(!std::isfinite(v[i])||!std::isfinite(work[i])||!std::isfinite(p.meanPressure))
                throw TrialFailure("Nonfinite native ramp exchange");
        }
        const double tol=1e-16+1e-10*std::max(r.volumeBefore,r.volumeAfter);
        const double balance=r.volumeAfter-r.volumeBefore-std::accumulate(v.begin(),v.end(),0.);
        if(!std::isfinite(balance)||std::abs(balance)>tol||std::abs(r.volumeResidual)>tol)
            throw TrialFailure("Native ramp storage balance failed");
        if(r.substeps==1){
            tangent.assign(n,Vector(n));
            for(std::size_t j=0;j<n;++j){
                const double d=r.ports[j].fluxState.dPressureDOutflow,value=-.5*(r.endTime-r.startTime)/d;
                if(!(d<0.)||!std::isfinite(d)||!std::isfinite(value)||!(value>0.)){tangent.clear();break;}
                tangent[j][j]=value;
            }
        }else if(auto jacobian=native_volume_jacobian(r);!jacobian.empty()){
            if(jacobian.size()!=n)throw std::logic_error("Native ramp tangent shape");
            tangent=std::move(jacobian);
            for(auto& row:tangent){
                if(row.size()!=n)throw std::logic_error("Native ramp tangent row shape");
                for(auto& x:row){if(!std::isfinite(x))throw TrialFailure("Nonfinite native ramp tangent");x=-x;}
            }
        }
        net_->commit();last_work_.swap(work);trial_jacobian_.swap(tangent);last_substeps_=r.substeps;return v;
    }catch(const TrialFailure&){net_->rollback();throw;}
     catch(const std::runtime_error& e){net_->rollback();throw TrialFailure(std::string("1D ramp integration failed: ")+e.what());}
     catch(...){net_->rollback();throw;}
}
Vector Cardio1DAdapter::advance(double t,double h,const Vector& p) {
    if(!std::isfinite(t)||t!=net_->time()||!std::isfinite(h)||h<=0||!std::isfinite(t+h)||t+h<=t||p.size()!=port_count())
        throw std::invalid_argument("Invalid 1D interval or port count");
    std::vector<eon::cardio1d::PortCommand> commands;
    commands.reserve(port_count());
    for(std::size_t i=0;i<p.size();++i) {
        if(!std::isfinite(p[i])) throw TrialFailure("Nonfinite 1D pressure");
        commands.push_back({net_->ports()[i].node,eon::cardio1d::Control::pressure,p[i]});
    }
    Vector v(p.size()),work(p.size());Matrix tangent;
    try {
        const auto r=native_window(*net_,h,commands,cfl_,max_substeps_,window_tangent_);
        if(r.ports.size()!=p.size()||r.startTime!=t||r.endTime!=t+h||r.volumeBefore!=net_->volume())
            throw std::logic_error("Native 1D exchange contract mismatch");
        if(!std::isfinite(r.volumeAfter)||r.volumeAfter<=0||!std::isfinite(r.volumeResidual))
            throw TrialFailure("Nonfinite native 1D inventory");
        for(std::size_t i=0;i<p.size();++i) {
            const auto& port=r.ports[i];
            if(port.node!=net_->ports()[i].node)throw std::logic_error("Native 1D port ordering changed");
            if(!std::isfinite(port.meanPressure)||std::abs(port.meanPressure-p[i])>1e-6+1e-8*std::abs(p[i]))
                throw TrialFailure("Native 1D static pressure mismatch");
            v[i]=-port.outwardVolume;work[i]=-port.outwardPressureWork;
            if(!std::isfinite(v[i])||!std::isfinite(work[i]))throw TrialFailure("Nonfinite native 1D exchange");
        }
        const double tol=1e-16+1e-10*std::max(r.volumeBefore,r.volumeAfter);
        const double residual=r.volumeAfter-r.volumeBefore-std::accumulate(v.begin(),v.end(),0.);
        if(!std::isfinite(residual)||std::abs(residual)>tol||std::abs(r.volumeResidual)>tol)
            throw TrialFailure("Native 1D storage balance failed");
        // The outgoing characteristic is frozen from the old reconstructed
        // interior face for one explicit step. Cross-port responses therefore
        // vanish for THIS substep only. Native dP/dQout includes the wall law
        // and subcritical state, and Q_in=-Q_out. Do not re-use it for a
        // subcycled macro window; its previous state depends on all ports.
        if(r.substeps==1){
            tangent.assign(p.size(),Vector(p.size()));
            for(std::size_t j=0;j<p.size();++j){
                const double d=r.ports[j].fluxState.dPressureDOutflow;
                const double value=-(r.endTime-r.startTime)/d;
                if(!(d<0.)||!std::isfinite(d)||!std::isfinite(value)||!(value>0.)){
                    tangent.clear();break;
                }
                tangent[j][j]=value;
            }
        }
        auto window_jacobian=native_volume_jacobian(r);
        if(r.substeps>1&&!window_jacobian.empty()){
            if(window_jacobian.size()!=p.size())throw std::logic_error("Native arterial tangent shape");
            tangent=std::move(window_jacobian);
            for(auto& row:tangent){
                if(row.size()!=p.size())throw std::logic_error("Native arterial tangent row shape");
                for(auto& value:row){if(!std::isfinite(value))throw TrialFailure("Nonfinite native arterial tangent");value=-value;}
            }
        }
        net_->commit();last_work_.swap(work);trial_jacobian_.swap(tangent);last_substeps_=r.substeps;return v;
    } catch(const TrialFailure&) {net_->rollback();throw;}
      catch(const std::runtime_error& e) {net_->rollback();throw TrialFailure(std::string("1D integration failed: ")+e.what());}
      catch(...) {net_->rollback();throw;}
}
Cardio1DWindowSensitivity Cardio1DAdapter::window_sensitivity_reference(double t,double h,
    const PressureWaveform& w,const Vector& steps)const{
    if(steps.size()!=port_count()||w.start_pa.size()!=port_count()||w.end_pa.size()!=port_count())
        throw std::invalid_argument("1D reference pressure shape");
    for(double d:steps)if(!std::isfinite(d)||!(d>0.))
        throw std::invalid_argument("Invalid 1D reference pressure step");
    struct Sample {
        Vector v,work;
        std::vector<eon::cardio1d::VesselSnapshot> fields;
        double inventory;
        std::size_t count;
    };
    auto evaluate=[&](const PressureWaveform& command){
        // The independent reference executes the ordinary native primal only.
        Cardio1DAdapter a(net_->cloneCommitted(),cfl_,max_substeps_,false);
        auto v=a.advance_waveform(t,h,command);
        return Sample{std::move(v),a.last_work_,a.network().committedFields(),a.network().volume(),a.last_substeps_};
    };
    const auto primal=evaluate(w);
    Cardio1DWindowSensitivity out;out.primal_substeps=primal.count;
    using Column=Cardio1DWindowSensitivity::Column;
    auto difference=[](const Vector& lo,const Vector& hi,double span){
        if(lo.size()!=hi.size())throw std::logic_error("1D field sensitivity shape changed");
        Vector result(lo.size());
        for(std::size_t i=0;i<result.size();++i){
            result[i]=(hi[i]-lo[i])/span;
            if(!std::isfinite(result[i]))throw TrialFailure("Nonfinite 1D reference derivative");
        }
        return result;
    };
    auto derivative=[&](std::size_t j,double d){
        auto lo=w,hi=w;
        lo.end_pa[j]-=d;hi.end_pa[j]+=d;
        if(w.kind==Waveform::held){lo.start_pa=lo.end_pa;hi.start_pa=hi.end_pa;}
        const double span=hi.end_pa[j]-lo.end_pa[j];
        if(!std::isfinite(span)||!(lo.end_pa[j]<w.end_pa[j]&&hi.end_pa[j]>w.end_pa[j]))
            throw std::invalid_argument("Unrepresentable 1D reference pressure perturbation");
        const auto a=evaluate(lo),b=evaluate(hi);
        if(a.count!=primal.count||b.count!=primal.count)
            throw TrialFailure("1D reference perturbation changes native substep count");
        if(a.fields.size()!=b.fields.size()||a.fields.size()!=primal.fields.size())
            throw std::logic_error("1D reference vessel topology changed");
        Column c;c.inward_volume=difference(a.v,b.v,span);c.pressure_work=difference(a.work,b.work,span);
        c.inventory=(b.inventory-a.inventory)/span;
        if(!std::isfinite(c.inventory))throw TrialFailure("Nonfinite inventory derivative");
        for(std::size_t i=0;i<a.fields.size();++i){
            const auto& x=a.fields[i];const auto& y=b.fields[i];
            if(x.label!=y.label||x.label!=primal.fields[i].label)
                throw std::logic_error("1D reference vessel order changed");
            c.fields.push_back({x.label,difference(x.area,y.area,span),
                difference(x.flow,y.flow,span),difference(x.previousArea,y.previousArea,span)});
        }
        return c;
    };
    auto discrepancy=[](const Vector& a,const Vector& b){
        if(a.size()!=b.size())throw std::logic_error("1D reference resolution shape changed");
        double max=0.;
        for(std::size_t i=0;i<a.size();++i){
            const double e=std::abs(a[i]-b[i]);
            if(!std::isfinite(e))throw TrialFailure("Nonfinite 1D reference discrepancy");
            max=std::max(max,e);
        }
        return max;
    };
    for(std::size_t j=0;j<steps.size();++j){
        const auto coarse=derivative(j,steps[j]);auto fine=derivative(j,.5*steps[j]);
        fine.exchange_difference=discrepancy(coarse.inward_volume,fine.inward_volume);
        fine.work_difference=discrepancy(coarse.pressure_work,fine.pressure_work);
        fine.inventory_difference=std::abs(coarse.inventory-fine.inventory);
        if(!std::isfinite(fine.inventory_difference))throw TrialFailure("Nonfinite inventory discrepancy");
        for(std::size_t i=0;i<fine.fields.size();++i){
            fine.area_difference=std::max(fine.area_difference,discrepancy(coarse.fields[i].area,fine.fields[i].area));
            fine.flow_difference=std::max(fine.flow_difference,discrepancy(coarse.fields[i].flow,fine.fields[i].flow));
            fine.previous_area_difference=std::max(fine.previous_area_difference,
                discrepancy(coarse.fields[i].previousArea,fine.fields[i].previousArea));
        }
        out.columns.push_back(std::move(fine));
    }
    return out;
}
}
