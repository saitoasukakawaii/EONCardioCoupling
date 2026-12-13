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
Cardio1DAdapter::Cardio1DAdapter(std::unique_ptr<eon::cardio1d::CoupledNetwork> net,
    double cfl,std::size_t max_substeps):net_(std::move(net)),cfl_(cfl),max_substeps_(max_substeps) {
    if(!net_||net_->hasTrial()||net_->ports().empty()||!std::isfinite(cfl_)||cfl_<=0||cfl_>1||!max_substeps_)
        throw std::invalid_argument("Invalid native 1D adapter");
}
std::size_t Cardio1DAdapter::port_count() const noexcept{return net_->ports().size();}
std::unique_ptr<Model> Cardio1DAdapter::clone() const {
    auto result=std::make_unique<Cardio1DAdapter>(net_->cloneCommitted(),cfl_,max_substeps_);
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
    net_.swap(next);last_work_.swap(work);trial_jacobian_.clear();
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
    // Always use the same midpoint waveform grid, even at a flat ramp:
    // collapsing a flat ramp to held would change the derivative/schedule
    // discontinuously under an arbitrarily small endpoint perturbation.
    auto candidate=std::make_unique<Cardio1DAdapter>(net_->cloneCommitted(),cfl_,max_substeps_);
    Vector volume(port_count()),work(port_count());Matrix tangent;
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
    net_.swap(candidate->net_);last_work_.swap(work);trial_jacobian_.swap(tangent);return volume;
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
        const auto r=net_->trialWindow(h,commands,cfl_,max_substeps_);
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
        net_->commit();last_work_.swap(work);trial_jacobian_.swap(tangent);return v;
    } catch(const TrialFailure&) {net_->rollback();throw;}
      catch(const std::runtime_error& e) {net_->rollback();throw TrialFailure(std::string("1D integration failed: ")+e.what());}
      catch(...) {net_->rollback();throw;}
}
}
