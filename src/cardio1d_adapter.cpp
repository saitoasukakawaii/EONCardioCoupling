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
// Preserve compatibility with unpatched newer upstream native libraries.
template<class Net> constexpr bool has_fixed_fields=requires(const Net& n,Net& mutable_n,double h,const Vector& x){
    n.supportsFixedFields();
    n.fixedFieldStep(h,x,x,x,x,.8).stateDirection;
    mutable_n.acceptFixedFieldStep(h,x,x,.8);
};
template<class Net> bool supports_fixed(const Net& n){
    if constexpr(has_fixed_fields<Net>)return n.supportsFixedFields();
    else return false;
}
struct FixedFieldReceipt{
    Vector state,outwardVolume,stateDirection,outwardVolumeDirection;
};
template<class Net> FixedFieldReceipt fixed_step(const Net& n,double h,const Vector& x,const Vector& p,
    const Vector& dx,const Vector& dp,double cfl){
    if constexpr(has_fixed_fields<Net>){
        auto r=n.fixedFieldStep(h,x,p,dx,dp,cfl);
        return {std::move(r.state),std::move(r.outwardVolume),std::move(r.stateDirection),std::move(r.outwardVolumeDirection)};
    }else throw std::invalid_argument("Native 1D fixed-field API unavailable");
}
template<class Net> auto fixed_accept(Net& n,double h,const Vector& x,const Vector& p,double cfl)
    ->decltype(n.trialWindow(h,std::vector<eon::cardio1d::PortCommand>{},cfl,1)){
    if constexpr(has_fixed_fields<Net>)return n.acceptFixedFieldStep(h,x,p,cfl);
    else throw std::invalid_argument("Native 1D fixed-field acceptance API unavailable");
}
struct FixedGrid{
    double start,end,cfl;std::size_t count,width;
    double endpoint(std::size_t k)const{return k==count?end:start+(end-start)*(double(k)/double(count));}
    double dt(std::size_t k)const{
        const double a=endpoint(k),b=endpoint(k+1),h=b-a;
        if(!std::isfinite(h)||h<=0.||a+h!=b)throw TrialFailure("Unrepresentable fixed FV substep");
        return h;
    }
    double weight(std::size_t k)const{return ((endpoint(k)-start)+.5*dt(k))/(end-start);}
};
FixedGrid fixed_grid(const eon::cardio1d::CoupledNetwork& n,double t,double h,double cfl,std::size_t max_steps){
    const double end=t+h;
    if(!supports_fixed(n)||n.hasTrial()||t!=n.time()||!std::isfinite(h)||h<=0.||
       !std::isfinite(end)||end<=t)throw std::invalid_argument("Unsupported fixed FV full-field model or clock");
    std::size_t cells=0;
    for(const auto& f:n.committedFields()){
        if(f.area.empty()||f.flow.size()!=f.area.size()||f.area.size()>100000-cells)
            throw std::invalid_argument("Fixed FV full-field local state bound");
        cells+=f.area.size();
    }
    if(!cells)throw std::invalid_argument("Empty fixed FV state");
    const auto width=2*cells;
    const double target=.65*cfl*n.maxDt(),count=std::max(1.,std::ceil((end-t)/target));
    if(!std::isfinite(target)||target<=0.||!std::isfinite(count)||count>256.||
       count>double(max_steps)||count>double(200000/width))
        throw TrialFailure("Fixed FV full-field substep bound");
    return {t,end,cfl,static_cast<std::size_t>(count),width};
}
Vector flatten(const eon::cardio1d::CoupledNetwork& n){
    Vector a,q;
    for(const auto& f:n.committedFields()){
        a.insert(a.end(),f.area.begin(),f.area.end());q.insert(q.end(),f.flow.begin(),f.flow.end());
    }
    a.insert(a.end(),q.begin(),q.end());return a;
}
struct FieldWindow{
    std::shared_ptr<const eon::cardio1d::CoupledNetwork> net;
    FixedGrid grid;Vector initial,state;
    PressureWaveform wave;
    FieldWindow(const eon::cardio1d::CoupledNetwork& n,FixedGrid g,Vector x,const PressureWaveform& w):
        net(n.cloneCommitted()),grid(g),initial(flatten(n)),state(std::move(x)),wave(w){
        if(state.size()!=grid.width*grid.count||w.start_pa.size()!=net->ports().size()||w.end_pa.size()!=net->ports().size()||
           (w.kind!=Waveform::held&&w.kind!=Waveform::linear)||(w.kind==Waveform::held&&w.start_pa!=w.end_pa))
            throw std::invalid_argument("Invalid fixed FV field/waveform shape");
        linearization::finite_vector(state,"Nonfinite fixed FV candidate");
        linearization::finite_vector(w.start_pa,"Nonfinite fixed FV initial pressure");
        linearization::finite_vector(w.end_pa,"Nonfinite fixed FV endpoint pressure");
        for(std::size_t k=0;k<grid.count;++k)for(std::size_t i=0;i<grid.width/2;++i)
            if(!(state[k*grid.width+i]>0.))throw TrialFailure("Nonpositive fixed FV candidate area");
    }
    Vector slice(const Vector& x,std::size_t k)const{
        return Vector(x.begin()+k*grid.width,x.begin()+(k+1)*grid.width);
    }
    std::size_t ports()const{return net->ports().size();}
    double weight(std::size_t k)const{return wave.kind==Waveform::held?1.:grid.weight(k);}
    Vector pressure(std::size_t k)const{
        if(wave.kind==Waveform::held)return wave.end_pa;
        Vector p(ports());for(std::size_t i=0;i<ports();++i)p[i]=std::lerp(wave.start_pa[i],wave.end_pa[i],weight(k));
        return p;
    }
    FixedFieldReceipt step(std::size_t k,const Vector& previousDirection,const Vector& dp)const{
        Vector p=dp;for(auto& v:p)v*=weight(k);
        try{return fixed_step(*net,grid.dt(k),k?slice(state,k-1):initial,pressure(k),
            previousDirection,p,grid.cfl);}
        catch(const std::runtime_error& e){throw TrialFailure(std::string("Native fixed FV field map: ")+e.what());}
    }
    struct Evaluation{Vector residual,volume;};
    Evaluation evaluate(const Vector& dx,const Vector& dp,bool derivative)const{
        if(dx.size()!=state.size()||dp.size()!=ports())throw std::invalid_argument("Fixed FV action shape");
        linearization::finite_vector(dx,"Nonfinite fixed FV field direction");
        linearization::finite_vector(dp,"Nonfinite fixed FV pressure direction");
        Evaluation result;result.residual.resize(state.size());result.volume.assign(ports(),0.);
        for(std::size_t k=0;k<grid.count;++k){
            const auto z=step(k,k?slice(dx,k-1):Vector(grid.width),dp);
            const auto& map=derivative?z.stateDirection:z.state;
            const auto& out=derivative?z.outwardVolumeDirection:z.outwardVolume;
            if(map.size()!=grid.width||out.size()!=ports())throw std::logic_error("Native fixed FV receipt shape");
            for(std::size_t i=0;i<grid.width;++i)result.residual[k*grid.width+i]=(derivative?dx:state)[k*grid.width+i]-map[i];
            for(std::size_t i=0;i<ports();++i)result.volume[i]-=out[i];
        }
        linearization::finite_vector(result.residual,"Nonfinite fixed FV residual");
        linearization::finite_vector(result.volume,"Nonfinite fixed FV exchange");return result;
    }
    Vector inverse(const Vector& rhs)const{
        if(rhs.size()!=state.size())throw std::invalid_argument("Fixed FV PC shape");
        Vector x; x.reserve(rhs.size());Vector previous(grid.width);
        for(std::size_t k=0;k<grid.count;++k){
            const auto z=step(k,previous,Vector(ports()));
            if(z.stateDirection.size()!=grid.width)throw std::logic_error("Native fixed FV PC receipt shape");
            for(std::size_t i=0;i<grid.width;++i)previous[i]=rhs[k*grid.width+i]+z.stateDirection[i];
            x.insert(x.end(),previous.begin(),previous.end());
        }
        linearization::finite_vector(x,"Nonfinite chronological FV inverse");return x;
    }
};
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
FullFieldErrorState Cardio1DAdapter::accepted_error_state()const{
    FullFieldErrorState out;
    for(const auto& f:net_->committedFields()){
        if(f.area.empty()||f.flow.size()!=f.area.size())
            throw std::logic_error("Invalid native accepted FV field shape");
        out.values.insert(out.values.end(),f.area.begin(),f.area.end());
        out.values.insert(out.values.end(),f.flow.begin(),f.flow.end());
        for(int component=0;component<2;++component)
            for(double area:f.area)out.scale.push_back(std::max(1e-12,area));
    }
    // previousArea is history at the preceding native substep, not an
    // endpoint observable at the same physical time for two different grids.
    return out;
}
FullFieldInitial Cardio1DAdapter::field_initial(double t,double h)const{
    const auto g=fixed_grid(*net_,t,h,cfl_,max_substeps_);const auto f=flatten(*net_);
    FullFieldInitial r;
    for(std::size_t k=0;k<g.count;++k){
        r.state.insert(r.state.end(),f.begin(),f.end());
        for(std::size_t i=0;i<g.width;++i){
            // Scale area and axial flow with reference cell area (one m/s
            // velocity unit), avoiding a zero scale at a resting flow.
            const double a=std::max(1e-12,f[i%(g.width/2)]);
            r.variable_scale.push_back(a);r.residual_scale.push_back(a);
        }
    }
    return r;
}
linearization::DomainActions Cardio1DAdapter::field_linearization(double t,double h,const Vector& x,const PressureWaveform& w)const{
    const auto b=std::make_shared<const FieldWindow>(*net_,fixed_grid(*net_,t,h,cfl_,max_substeps_),x,w);
    auto e=b->evaluate(Vector(x.size()),Vector(b->ports()),false);
    linearization::DomainActions d;d.residual=std::move(e.residual);d.volume=std::move(e.volume);
    d.A=[b](const Vector& dx){return b->evaluate(dx,Vector(b->ports()),true).residual;};
    d.B=[b](const Vector& dp){return b->evaluate(Vector(b->state.size()),dp,true).residual;};
    d.C=[b](const Vector& dx){return b->evaluate(dx,Vector(b->ports()),true).volume;};
    d.D=[b](const Vector& dp){return b->evaluate(Vector(b->state.size()),dp,true).volume;};
    d.solve_A=[b](const Vector& r){return b->inverse(r);};
    return d;
}
Vector Cardio1DAdapter::accept_field(double t,double h,const Vector& x,const PressureWaveform& w){
    const FieldWindow b(*net_,fixed_grid(*net_,t,h,cfl_,max_substeps_),x,w);
    const auto e=b.evaluate(Vector(x.size()),Vector(b.ports()),false);
    const auto scales=field_initial(t,h).residual_scale;
    for(std::size_t i=0;i<x.size();++i)
        if(std::abs(e.residual[i])>1e-9*scales[i])throw TrialFailure("Unconverged native fixed FV field");
    auto candidate=net_->cloneCommitted();Vector v(b.ports()),work(b.ports());
    try{
        for(std::size_t k=0;k<b.grid.count;++k){
            const auto r=fixed_accept(*candidate,b.grid.dt(k),b.slice(x,k),b.pressure(k),cfl_);
            if(r.endTime!=b.grid.endpoint(k+1)||r.ports.size()!=b.ports())
                throw std::logic_error("Fixed FV acceptance clock/port mismatch");
            for(std::size_t i=0;i<b.ports();++i){
                if(r.ports[i].node!=candidate->ports()[i].node)throw std::logic_error("Fixed FV port order changed");
                v[i]-=r.ports[i].outwardVolume;work[i]-=r.ports[i].outwardPressureWork;
            }
        }
    }catch(const std::runtime_error& ex){throw TrialFailure(std::string("Native fixed FV acceptance: ")+ex.what());}
    linearization::finite_vector(v,"Nonfinite accepted fixed FV exchange");
    linearization::finite_vector(work,"Nonfinite accepted fixed FV work");
    for(std::size_t i=0;i<b.ports();++i)if(std::abs(v[i]-e.volume[i])>1e-16+1e-10*std::abs(e.volume[i]))
        throw TrialFailure("Native fixed FV exchange differs from candidate equation");
    net_.swap(candidate);last_work_.swap(work);trial_jacobian_.clear();last_substeps_=b.grid.count;return v;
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
