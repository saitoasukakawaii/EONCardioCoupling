#pragma once
#include <sstream>
#include <iomanip>
#include <eoncardiocoupling/full_field.hpp>
#include <eoncardiocoupling/periodic.hpp>

namespace eon::cardio::coupling {

// Full-field counterpart of run_periodic. The observer returns physical
// endpoint channels, not a flattened macro-window Newton unknown vector.
// Both callbacks must be pure with respect to accepted numerical state.
using FullFieldPeriodicObserver=std::function<Vector(const FullFieldCoupler&)>;
using FullFieldPeriodicStepLimit=std::function<double(const FullFieldCoupler&)>;

// One notification per accepted step, never for rejected attempts. Indices
// are one-based. Limiting or retry can split one nominal window, so use the
// report start/end times to distinguish its steps. References are borrowed
// only for the call. Buffer external observations until on_completed_beat:
// throwing here rolls back the provisional beat, not external side effects.
using FullFieldPeriodicWindowObserver=std::function<void(const FullFieldCoupler&,
    const FullFieldReport&,std::size_t beat,std::size_t phase,std::size_t nominal_window)>;

// A completed-beat callback runs AFTER the beat is committed. A failure of
// that external callback does not roll back a successful numerical beat.
// A failure in a trial, step limiter or state observer leaves c at its last
// completed beat. Incomplete beats never enter the convergence comparison.
inline PeriodicReport run_full_field_periodic(
    FullFieldCoupler& c,const PeriodicOptions& p,const FullFieldPeriodicObserver& observe,
    const FullFieldOptions& o={},const FullFieldPeriodicStepLimit& step_limit={},
    const std::function<void(const PeriodicReport&)>& on_completed_beat={},
    const FullFieldPeriodicWindowObserver& on_accepted_window={}){
    const auto positive=[](double x){return std::isfinite(x)&&x>0.;};
    const auto finite=[](const Vector& x){
        return std::all_of(x.begin(),x.end(),[](double v){return std::isfinite(v);});
    };
    if(!observe||!positive(p.period_s)||!positive(p.max_step_s)||!positive(p.min_step_s)||
       p.min_step_s>p.max_step_s||p.phases<2||!p.max_cycles||!p.consecutive||!p.max_steps_per_phase||
       !positive(p.pressure_abs_pa)||!positive(p.flow_abs_m3_s)||!std::isfinite(p.relative)||p.relative<0.||
       p.state_abs.empty()||!std::all_of(p.state_abs.begin(),p.state_abs.end(),positive))
        throw std::invalid_argument("Invalid full-field periodic controls");
    const double nominal_count=std::ceil((p.period_s/static_cast<double>(p.phases))/p.max_step_s);
    if(!positive(nominal_count)||nominal_count>static_cast<double>(p.max_steps_per_phase)||
       nominal_count>=static_cast<double>(std::numeric_limits<std::size_t>::max()))
        throw TrialFailure("Full-field periodic nominal subwindow limit");
    const auto windows=static_cast<std::size_t>(nominal_count);
    const double origin=c.time_s();
    const auto initial=observe(c);
    if(initial.size()!=p.state_abs.size()||!finite(initial))
        throw std::invalid_argument("Invalid full-field periodic observer sample");
    PeriodicReport report;
    Vector abs_tol;
    for(std::size_t j=0;j<p.phases;++j)
        report.phase_s.push_back(p.period_s*(static_cast<double>(j+1)/p.phases));
    for(std::size_t k=0;k<p.max_cycles;++k){
        auto trial=c.clone();
        Matrix current;
        std::size_t steps=0,rejected=0;
        for(std::size_t j=0;j<p.phases;++j){
            const double target=origin+p.period_s*(static_cast<double>(k)+static_cast<double>(j+1)/p.phases);
            const double start=trial.time_s();
            if(!std::isfinite(target)||target<=start)
                throw TrialFailure("Unrepresentable full-field periodic phase boundary");
            Vector volumes;
            std::vector<std::size_t> layout;
            std::size_t phase_steps=0;
            for(std::size_t w=0;w<windows;++w){
                const double stop=w+1==windows?target:start+(target-start)*(static_cast<double>(w+1)/nominal_count);
                if(!(stop>trial.time_s()))
                    throw TrialFailure("Unrepresentable full-field periodic subwindow");
                while(trial.time_s()<stop){
                    if(++phase_steps>p.max_steps_per_phase)
                        throw TrialFailure("Full-field periodic phase step limit");
                    const double t=trial.time_s(),remaining=stop-t;
                    double h=remaining;
                    if(step_limit){
                        const double cap=step_limit(trial);
                        if(!positive(cap))throw TrialFailure("Invalid full-field periodic step limit");
                        if(remaining>cap){
                            // Split the last two subwindows evenly instead of
                            // leaving a roundoff-sized terminal step.
                            h=remaining-cap<=cap?.5*remaining:cap;
                        }
                    }
                    if(!positive(h)||t+h<=t||t+h>stop)
                        throw TrialFailure("Unrepresentable full-field periodic step");
                    FullFieldReport r;
                    try{r=trial.step_with_retry(h,std::min(h,p.min_step_s),o);}
                    catch(const TrialFailure& e){
                        std::ostringstream message;
                        message<<"Full-field periodic beat "<<k+1<<" phase "<<j+1<<" subwindow "<<w+1
                               <<std::setprecision(std::numeric_limits<double>::max_digits10)
                               <<" t="<<t<<" dt="<<h<<": "<<e.what();
                        throw TrialFailure(message.str());
                    }
                    if(r.start_s!=t||!(r.end_s>t)||r.end_s>stop||trial.time_s()!=r.end_s)
                        throw TrialFailure("Invalid full-field periodic accepted clock");
                    ++steps;rejected+=r.rejected_steps;
                    Vector flat;std::vector<std::size_t> shape;
                    for(const auto& v:r.inward_volume_m3){
                        shape.push_back(v.size());flat.insert(flat.end(),v.begin(),v.end());
                    }
                    if(!finite(flat)||flat.empty())
                        throw TrialFailure("Invalid full-field periodic accepted exchange");
                    if(volumes.empty()){volumes.assign(flat.size(),0.);layout=shape;}
                    if(shape!=layout||flat.size()!=volumes.size())
                        throw std::logic_error("Full-field periodic port layout changed");
                    for(std::size_t i=0;i<flat.size();++i)volumes[i]+=flat[i];
                    if(on_accepted_window)on_accepted_window(trial,r,k+1,j+1,w+1);
                }
            }
            Vector row=trial.pressure_pa();
            if(row.empty())throw std::logic_error("Empty full-field periodic pressure state");
            for(double v:volumes)row.push_back(v/(target-start));
            const auto state=observe(trial);
            if(state.size()!=p.state_abs.size())throw std::logic_error("Full-field periodic observer shape changed");
            row.insert(row.end(),state.begin(),state.end());
            if(!finite(row))throw TrialFailure("Nonfinite full-field periodic sample");
            if(abs_tol.empty()){
                abs_tol.assign(trial.pressure_pa().size(),p.pressure_abs_pa);
                abs_tol.insert(abs_tol.end(),volumes.size(),p.flow_abs_m3_s);
                abs_tol.insert(abs_tol.end(),p.state_abs.begin(),p.state_abs.end());
            }
            if(row.size()!=abs_tol.size())throw std::logic_error("Full-field periodic sample shape changed");
            current.push_back(std::move(row));
        }
        double worst=std::numeric_limits<double>::infinity();
        std::size_t worst_j=0,worst_i=0,stable=0;
        if(!report.last_cycle.empty()){
            worst=0.;
            for(std::size_t j=0;j<current.size();++j)
                for(std::size_t i=0;i<abs_tol.size();++i){
                    const double a=current[j][i],b=report.last_cycle[j][i];
                    const double scale=abs_tol[i]+p.relative*std::max(std::abs(a),std::abs(b));
                    const double error=std::abs(a-b)/scale;
                    if(!positive(scale)||!std::isfinite(error))
                        throw TrialFailure("Invalid full-field periodic error scale");
                    if(error>worst){worst=error;worst_j=j;worst_i=i;}
                }
            stable=worst<=1.?report.stable_cycles+1:0;
        }
        c=std::move(trial);
        report.last_cycle=std::move(current);
        report.cycles=k+1;report.stable_cycles=stable;
        report.worst_scaled_error=worst;report.worst_phase=worst_j;report.worst_channel=worst_i;
        report.accepted_steps+=steps;report.rejected_steps+=rejected;
        report.converged=stable>=p.consecutive;
        if(on_completed_beat)on_completed_beat(report);
        if(report.converged)break;
    }
    return report;
}
} // namespace eon::cardio::coupling
