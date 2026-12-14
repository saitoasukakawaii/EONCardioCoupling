#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <stdexcept>
#include <utility>

namespace eon::cardio::coupling {
// Phase-matched convergence of sampled interface pressures, bin-average port
// flows and explicitly selected physical state. Cumulative ledgers, absolute
// clock and counters are not periodic state variables. The observer is pure;
// the caller must supply every physical state needed for its qualification.
struct PeriodicOptions {
    double period_s=0.8, max_step_s=0.01, min_step_s=1e-9;
    std::size_t phases=128, max_cycles=200, consecutive=2, max_steps_per_phase=10000;
    double pressure_abs_pa=0.1, flow_abs_m3_s=1e-10, relative=1e-5;
    Vector state_abs; // positive absolute tolerances in observer channel units
};
struct PeriodicReport {
    bool converged=false;
    std::size_t cycles=0, stable_cycles=0, accepted_steps=0, rejected_steps=0;
    std::size_t worst_phase=0,worst_channel=0;
    double worst_scaled_error=std::numeric_limits<double>::infinity();
    Vector phase_s;
    // Each row: endpoint pressures, mean inward port flows (model/port order),
    // then observed physical state. Do not compare final endpoint alone.
    Matrix last_cycle;
};
using PeriodicObserver=std::function<Vector(const Coupler&)>;
// Invoked for each accepted window within the provisional beat. A later
// failure can roll back that entire beat: consume observations only with a
// successful completed-beat receipt. No observer is installed by default.
using PeriodicWindowObserver=std::function<void(const Coupler&,const StepReport&,
    std::size_t beat,std::size_t phase,std::size_t nominal_window)>;

inline PeriodicReport run_periodic(Coupler& c,const PeriodicOptions& p,
                                  const PeriodicObserver& observe,const Options& o={},
                                  const std::function<void(const PeriodicReport&)>& on_completed_beat={},
                                  const PeriodicWindowObserver& on_accepted_window={}) {
    auto positive=[](double x){return std::isfinite(x)&&x>0;};
    if(!observe||!positive(p.period_s)||!positive(p.max_step_s)||!positive(p.min_step_s)||
       p.min_step_s>p.max_step_s||p.phases<2||!p.max_cycles||!p.consecutive||!p.max_steps_per_phase||
       !positive(p.pressure_abs_pa)||!positive(p.flow_abs_m3_s)||!std::isfinite(p.relative)||p.relative<0||
       p.state_abs.empty()||!std::all_of(p.state_abs.begin(),p.state_abs.end(),positive))
        throw std::invalid_argument("Invalid periodic controls or missing state tolerances");
    // Choose one nominal subwindow count for every phase and every beat.
    // Absolute-time subtraction cannot determine the integer count reliably:
    // the rounded duration may straddle an integer ratio across phases/beats.
    const double phase_duration=p.period_s/static_cast<double>(p.phases);
    const double nominal_count=std::ceil(phase_duration/p.max_step_s);
    if(!positive(nominal_count)||nominal_count>static_cast<double>(p.max_steps_per_phase))
        throw TrialFailure("Periodic nominal subwindow limit");
    const auto windows=static_cast<std::size_t>(nominal_count);
    const double origin=c.time_s();
    auto check=[](const Vector& x){for(double v:x)if(!std::isfinite(v))throw TrialFailure("Nonfinite periodic sample");};
    const auto initial=observe(c);
    if(initial.size()!=p.state_abs.size())throw std::invalid_argument("Periodic observer shape mismatch");
    check(initial);
    PeriodicReport report;
    for(std::size_t j=0;j<p.phases;++j)
        report.phase_s.push_back(p.period_s*(static_cast<double>(j+1)/p.phases));
    Vector abs_tol;
    for(std::size_t k=0;k<p.max_cycles;++k){
        // Accept whole beats atomically. A failed integration or observer
        // leaves the original at its last completed beat.
        auto trial=c.clone();
        Matrix current;
        std::size_t steps=0,rejected=0;
        for(std::size_t j=0;j<p.phases;++j){
            const double target=origin+p.period_s*(static_cast<double>(k)+static_cast<double>(j+1)/p.phases);
            const double start=trial.time_s();
            if(!std::isfinite(target)||target<=start)throw TrialFailure("Unrepresentable periodic phase boundary");
            Vector volumes;
            std::size_t phase_steps=0;
            // Index each nominal subwindow independently from the phase start.
            // Repeated t += max_step can leave a residual of a few ulps at
            // a later absolute time, even when phase/max_step is integral.
            for(std::size_t w=0;w<windows;++w){
              const double stop=(w+1==windows)?target:
                  start+(target-start)*(static_cast<double>(w+1)/nominal_count);
              if(!(stop>trial.time_s()))throw TrialFailure("Unrepresentable indexed subwindow");
              while(trial.time_s()<stop){
                if(++phase_steps>p.max_steps_per_phase)throw TrialFailure("Periodic phase step limit");
                const double dt=stop-trial.time_s();
                StepReport r;
                try{r=trial.step_with_retry(dt,std::min(dt,p.min_step_s),o);}
                catch(const TrialFailure& e){
                    throw TrialFailure("Periodic beat "+std::to_string(k+1)+
                        " phase "+std::to_string(j+1)+" subwindow "+std::to_string(w+1)+
                        " t="+std::to_string(trial.time_s())+" dt="+std::to_string(dt)+": "+e.what());
                }
                if(!(r.end_s>r.start_s)||r.end_s>stop)throw TrialFailure("Periodic subwindow overshoot");
                ++steps;rejected+=r.rejected_steps;
                if(on_accepted_window)on_accepted_window(trial,r,k+1,j+1,w+1);
                Vector flat;
                for(const auto& v:r.inward_volume_m3)flat.insert(flat.end(),v.begin(),v.end());
                if(volumes.empty())volumes.assign(flat.size(),0.);
                if(flat.size()!=volumes.size())throw std::logic_error("Periodic flow shape changed");
                for(std::size_t i=0;i<flat.size();++i)volumes[i]+=flat[i];
              }
            }
            Vector row=trial.pressure_pa();
            for(double v:volumes)row.push_back(v/(target-start));
            auto state=observe(trial);
            if(state.size()!=p.state_abs.size())throw std::logic_error("Periodic observer shape changed");
            row.insert(row.end(),state.begin(),state.end());check(row);
            if(abs_tol.empty()){
                abs_tol.assign(trial.pressure_pa().size(),p.pressure_abs_pa);
                abs_tol.insert(abs_tol.end(),volumes.size(),p.flow_abs_m3_s);
                abs_tol.insert(abs_tol.end(),p.state_abs.begin(),p.state_abs.end());
            }
            if(row.size()!=abs_tol.size())throw std::logic_error("Periodic sample shape changed");
            current.push_back(std::move(row));
        }
        double worst=std::numeric_limits<double>::infinity();
        std::size_t worst_j=0,worst_i=0,stable=0;
        if(!report.last_cycle.empty()){
            worst=0;
            for(std::size_t j=0;j<current.size();++j)
                for(std::size_t i=0;i<abs_tol.size();++i){
                    const double a=current[j][i],b=report.last_cycle[j][i];
                    const double scale=abs_tol[i]+p.relative*std::max(std::abs(a),std::abs(b));
                    const double err=std::abs(a-b)/scale;
                    if(!positive(scale)||!std::isfinite(err))throw TrialFailure("Invalid periodic error scale");
                    if(err>worst){worst=err;worst_j=j;worst_i=i;}
                }
            stable=worst<=1?report.stable_cycles+1:0;
        }
        c=std::move(trial);
        report.last_cycle=std::move(current);
        report.cycles=k+1;report.stable_cycles=stable;report.worst_scaled_error=worst;
        report.worst_phase=worst_j;report.worst_channel=worst_i;
        report.accepted_steps+=steps;report.rejected_steps+=rejected;
        report.converged=stable>=p.consecutive;
        if(on_completed_beat)on_completed_beat(report);
        if(report.converged)break;
    }
    return report;
}
} // namespace eon::cardio::coupling
