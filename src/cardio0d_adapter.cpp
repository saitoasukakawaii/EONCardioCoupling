#include <eoncardiocoupling/cardio0d_adapter.hpp>
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <set>

namespace eon::cardio::coupling {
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
    state_=net.initial();
    initial_volume_=std::accumulate(state_.v.begin(),state_.v.end(),0.0);
    if(!std::isfinite(initial_volume_)||!std::isfinite(supplied_))
        throw std::invalid_argument("Nonfinite initial 0D inventory or supply");
}
Vector Cardio0DAdapter::advance(double t,double h,const Vector& p) {
    const double end=t+h;
    if(!std::isfinite(t)||t!=time_||!std::isfinite(h)||h<=0||!std::isfinite(end)||end<=t||p.size()!=ports_.size())
        throw std::invalid_argument("Invalid 0D adapter interval or port count; start time must match state");
    const double count=std::ceil((end-t)/max_h_);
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
        const eon::cardio::Network net(cfg);
        for(std::size_t k=0;k<n;++k) {
            const double time=(k+1==n)?end:t+(end-t)*(static_cast<double>(k+1)/static_cast<double>(n));
            const double dt=time-previous;
            if(!(dt>0)) throw TrialFailure("Unrepresentable 0D substep");
            auto next=net.step(time,dt,next_state);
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
double Cardio0DAdapter::storage_change_m3() const {
    return m3_per_ml*(std::accumulate(state_.v.begin(),state_.v.end(),0.0)-initial_volume_);
}
} // namespace eon::cardio::coupling
