#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

namespace eon::cardio::coupling {
namespace {
// Exact, versioned identity of the initial configuration, not the mutable port values.
std::string config_identity(const eon::cardio::Config& c,const std::vector<std::size_t>& ports,double max_h) {
    std::ostringstream s;s.imbue(std::locale::classic());s<<std::setprecision(std::numeric_limits<double>::max_digits10);
    auto str=[&](const std::string& v){s<<std::quoted(v)<<' ';};
    auto nums=[&](std::initializer_list<double> v){for(double x:v)s<<x<<' ';};
    str("EONCardio0D:01d285332ca03dda19558f3aeb7b230e3ce13f57:1");str(c.title);
    nums({c.hr,c.tol,max_h});s<<c.steps_per_cycle<<' '<<c.max_cycles<<' '<<c.min_cycles<<' '<<c.stable_cycles<<' '
       <<c.rk4<<' '<<c.relative_l2<<' '<<c.bounded_leaflet<<' ';
    s<<ports.size()<<' ';for(auto i:ports)s<<i<<' ';
    s<<c.nodes.size()<<' ';for(const auto& n:c.nodes){str(n.name);s<<static_cast<int>(n.activation)<<' ';
        nums({n.ep,n.ea,n.vinit,n.v0,n.pext,n.s,n.slope,n.start,n.rise,n.fall,n.tau1,n.tau2,n.m1,n.m2,n.ks,n.kappa,n.mu_av,n.beta,n.pactive,n.qsource});}
    s<<c.branches.size()<<' ';for(const auto& b:c.branches){str(b.name);str(b.from);str(b.to);s<<b.valve<<' ';
        nums({b.r,b.l,b.k,b.qinit,b.cq,b.kp,b.kf,b.kb,b.kv,b.stop,b.reference,b.min_angle});
        s<<bool(b.dynamic_valve)<<' ';if(b.dynamic_valve){const auto& v=*b.dynamic_valve;nums({v.amax,v.amin,v.length,v.kvo,v.kvc,v.rho,v.zeta0});}
        s<<bool(b.bed)<<' ';if(b.bed){const auto& v=*b.bed;nums({v.r0,v.ptm0,v.pzf,v.pext});}}
    s<<c.diaphragms.size()<<' ';for(const auto& d:c.diaphragms){str(d.name);str(d.atrium);str(d.ventricle);nums({d.mass,d.area,d.ke,d.kf,d.ksta,d.kstv});}
    s<<c.hearts.size()<<' ';for(const auto& h:c.hearts){str(h.name);str(h.la);str(h.lv);str(h.ra);str(h.rv);nums({h.kpc,h.vpc0,h.phi,h.vextra});}
    s<<c.coronary.size()<<' ';for(const auto& l:c.coronary){str(l.name);str(l.from);str(l.to);str(l.heart);str(l.wall);nums({l.depth,l.alpha,l.c1,l.c2,l.v1,l.v2,l.ptm1,l.ptm2,l.r1,l.rm,l.r2});}
    return s.str();
}
constexpr auto state_members={&eon::cardio::State::p,&eon::cardio::State::v,&eon::cardio::State::q,
    &eon::cardio::State::motion,&eon::cardio::State::ppc,&eon::cardio::State::qforward,&eon::cardio::State::qmean};
}

Cardio0DAdapter::Cardio0DAdapter(eon::cardio::Config cfg,
        std::vector<std::string> names,double max_h)
    : cfg_(std::move(cfg)),max_h_(max_h),initial_volume_(0) {
    if(names.empty() || !std::isfinite(max_h_) || max_h_<=0)
        throw std::invalid_argument("Invalid 0D adapter ports/substep");
    const eon::cardio::Network net(cfg_); // upstream topology validation
    std::map<std::string,std::size_t> index;
    for(std::size_t i=0;i<cfg_.nodes.size();++i) {
        index.emplace(cfg_.nodes[i].name,i); supplied_+=cfg_.nodes[i].qsource;
    }
    std::set<std::size_t> unique;
    for(const auto& name:names) {
        auto it=index.find(name);
        if(it==index.end() || cfg_.nodes[it->second].activation!=eon::cardio::Activation::pressure ||
           !unique.insert(it->second).second)
            throw std::invalid_argument("0D port must be a unique prescribed pressure node: "+name);
        ports_.push_back(it->second); crossings_.emplace_back();
    }
    for(std::size_t j=0;j<cfg_.branches.size();++j) {
        const auto& b=cfg_.branches[j];
        auto add=[&](const std::string& name,double sign) {
            const auto i=index.at(name);
            if(cfg_.nodes[i].activation!=eon::cardio::Activation::pressure) return;
            auto it=std::find(ports_.begin(),ports_.end(),i);
            if(it==ports_.end()) other_crossings_.emplace_back(j,sign);
            else crossings_[static_cast<std::size_t>(it-ports_.begin())].emplace_back(j,sign);
        };
        add(b.from,1);add(b.to,-1);
    }
    for(const auto& c:crossings_) if(c.empty()) throw std::invalid_argument("Isolated 0D port");
    identity_=config_identity(cfg_,ports_,max_h_);
    state_=net.initial();
    initial_volume_=std::accumulate(state_.v.begin(),state_.v.end(),0.0);
    if(!std::isfinite(initial_volume_)||!std::isfinite(supplied_))
        throw std::invalid_argument("Nonfinite initial 0D inventory or supply");
}
Vector Cardio0DAdapter::advance(double t,double h,const Vector& p) {return advance_waveform(t,h,{p,p,Waveform::held});}
Vector Cardio0DAdapter::advance_waveform(double t,double h,const PressureWaveform& wave) {
    const auto& p=wave.end_pa;
    const bool linear=wave.kind==Waveform::linear&&wave.start_pa!=p;
    if(wave.start_pa.size()!=p.size())throw std::invalid_argument("0D waveform size mismatch");
    for(double v:wave.start_pa)if(!std::isfinite(v))throw TrialFailure("Nonfinite 0D start pressure");
#ifndef EON_CARDIO0D_STAGE_WAVEFORM
    if(linear&&cfg_.rk4)throw std::invalid_argument("Variable-pressure RK4 requires upstream stage-aware boundary evaluation");
#endif
    const double end=t+h;
    if(!std::isfinite(t)||t!=time_||!std::isfinite(h)||h<=0||!std::isfinite(end)||end<=t||p.size()!=ports_.size())
        throw std::invalid_argument("Invalid 0D adapter interval or port count; start time must match state");
    // At large absolute times a nominal integral ratio (e.g. five .0002 s
    // substeps per .001 s macrostep) can straddle an integer in binary64.
    // Snap only within clock roundoff, never by changing the physics tolerance.
    const double span=end-t;
    const double slack=8*std::numeric_limits<double>::epsilon()*std::max({std::abs(t),std::abs(end),max_h_});
    if(slack>1e-6*max_h_)throw TrialFailure("0D clock resolution inadequate for substep");
    const double count=std::max(1.,std::ceil((span-slack)/max_h_));
    if(!std::isfinite(count)||count<1||count>1000000) throw TrialFailure("0D substep limit");
    const auto n=static_cast<std::size_t>(count);
    // Local copies also protect the adapter when advanced outside Coupler.
    auto cfg=cfg_;auto next_state=state_;double external=external_;
    for(std::size_t i=0;i<p.size();++i) {
        if(!std::isfinite(p[i])) throw TrialFailure("Nonfinite 0D interface pressure");
        cfg.nodes[ports_[i]].pext=p[i]/pa_per_mmhg;
    }
    Vector vol(p.size(),0);
    double previous=t;
    try {
        std::optional<eon::cardio::Network> net;
        if(!linear||cfg.rk4)net.emplace(cfg);
#ifdef EON_CARDIO0D_STAGE_WAVEFORM
        Vector stage_start(cfg.nodes.size()),stage_end(cfg.nodes.size());
        for(std::size_t i=0;i<cfg.nodes.size();++i)
            stage_start[i]=stage_end[i]=cfg.nodes[i].pext;
#endif
        for(std::size_t k=0;k<n;++k) {
            const double time=(k+1==n)?end:t+(end-t)*(static_cast<double>(k+1)/static_cast<double>(n));
            const double dt=time-previous;
            if(!(dt>0)||dt>max_h_+slack) throw TrialFailure("Unrepresentable 0D substep or step above limit");
            if(linear&&!cfg.rk4){
                const double a=static_cast<double>(k+1)/static_cast<double>(n);
                for(std::size_t i=0;i<p.size();++i)cfg.nodes[ports_[i]].pext=((1-a)*wave.start_pa[i]+a*p[i])/pa_per_mmhg;
                net.emplace(cfg);
            }
            eon::cardio::State next;
#ifdef EON_CARDIO0D_STAGE_WAVEFORM
            if(linear&&cfg.rk4){
                const double a=static_cast<double>(k)/static_cast<double>(n);
                const double b=static_cast<double>(k+1)/static_cast<double>(n);
                for(std::size_t i=0;i<p.size();++i){
                    stage_start[ports_[i]]=((1-a)*wave.start_pa[i]+a*p[i])/pa_per_mmhg;
                    stage_end[ports_[i]]=((1-b)*wave.start_pa[i]+b*p[i])/pa_per_mmhg;
                }
                next=net->step_pressure_linear(time,dt,next_state,stage_start,stage_end);
            }else
#endif
                next=net->step(time,dt,next_state);
            // RK4 uses stage-weighted flow; backward Euler uses end-step flow.
            const auto& q=cfg.rk4?next.qmean:next.q;
            if(q.size()!=cfg.branches.size()) throw std::logic_error("Upstream 0D flux quadrature contract changed");
            auto sum=[&](const auto& c) {
                double v=0;for(auto entry:c) v+=entry.second*q.at(entry.first);return v;
            };
            for(std::size_t i=0;i<vol.size();++i) {
                vol[i]+=dt*m3_per_ml*sum(crossings_[i]);
                if(!std::isfinite(vol[i])) throw TrialFailure("Nonfinite 0D port volume");
            }
            external+=dt*m3_per_ml*(supplied_+sum(other_crossings_));
            if(!std::isfinite(external)) throw TrialFailure("Nonfinite 0D external volume");
            next_state=std::move(next);previous=time;
        }
    } catch(const TrialFailure&) {throw;}
      catch(const std::runtime_error& e) {throw TrialFailure(std::string("0D integration failed: ")+e.what());}
    state_=std::move(next_state);cfg_=std::move(cfg);external_=external;time_=end;
    return vol;
}
std::string Cardio0DAdapter::checkpoint() const {
    std::ostringstream s;s.imbue(std::locale::classic());s<<std::setprecision(std::numeric_limits<double>::max_digits10);
    s<<"CARDIO0D 1 "<<std::quoted(identity_)<<' '<<time_<<' '<<external_<<' '<<initial_volume_<<' ';
    for(auto i:ports_)s<<cfg_.nodes[i].pext<<' ';
    for(auto member:state_members){const auto& v=state_.*member;s<<v.size()<<' ';for(double x:v)s<<x<<' ';}
    return s.str();
}
void Cardio0DAdapter::restore_checkpoint(const std::string& data) {
    std::istringstream s(data);s.imbue(std::locale::classic());
    std::string tag,identity;int version=0;double t=0,ext=0,initial=0;
    if(!(s>>tag>>version>>std::quoted(identity)>>t>>ext>>initial)||tag!="CARDIO0D"||version!=1||
       identity!=identity_||!std::isfinite(t)||t<0||!std::isfinite(ext)||initial!=initial_volume_)
        throw std::invalid_argument("Incompatible 0D checkpoint");
    auto cfg=cfg_;auto next=state_;
    for(auto i:ports_)if(!(s>>cfg.nodes[i].pext)||!std::isfinite(cfg.nodes[i].pext))throw std::invalid_argument("Invalid 0D checkpoint pressure");
    for(auto member:state_members){
        auto& v=next.*member;std::size_t n=0;
        if(!(s>>n)||n!=v.size())throw std::invalid_argument("0D checkpoint state shape mismatch");
        for(double& x:v)if(!(s>>x)||!std::isfinite(x))throw std::invalid_argument("Nonfinite or truncated 0D checkpoint");
    }
    for(double v:next.v)if(v<-1e-9)throw std::invalid_argument("Negative checkpoint volume");
    for(double q:next.qforward)if(q<0)throw std::invalid_argument("Negative forward-flow checkpoint value");
    for(auto i:ports_)if(std::abs(next.p[i]-cfg.nodes[i].pext)>1e-6+1e-7*std::abs(cfg.nodes[i].pext))
        throw std::invalid_argument("0D checkpoint boundary mismatch");
    s>>std::ws;if(!s.eof())throw std::invalid_argument("Trailing 0D checkpoint data");
    cfg_=std::move(cfg);state_=std::move(next);time_=t;external_=ext;
}
void Cardio0DAdapter::validate_checkpoint_time(double t)const {
    if(t!=time_)throw std::invalid_argument("0D checkpoint clock differs from coupling clock");
}
double Cardio0DAdapter::storage_change_m3() const {
    return m3_per_ml*(std::accumulate(state_.v.begin(),state_.v.end(),0.0)-initial_volume_);
}
} // namespace eon::cardio::coupling
