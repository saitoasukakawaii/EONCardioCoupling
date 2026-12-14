#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <eoncardiocoupling/full_field.hpp>
#include <eoncardio0d/cardio.hpp>
#include <utility>

namespace eon::cardio::coupling {
// Adapter for EONCardio0D Network::step, using prescribed-pressure nodes as ports.
// Network states are copied, not restarted, during coupling trials.
class Cardio0DAdapter final : public FullFieldModel {
public:
    Cardio0DAdapter(eon::cardio::Config cfg, std::vector<std::string> pressure_ports,
                    double max_substep_s);
    std::size_t port_count() const noexcept override { return ports_.size(); }
    std::unique_ptr<Model> clone() const override { return std::make_unique<Cardio0DAdapter>(*this); }
    Vector advance(double t, double h, const Vector& pressure_pa) override;
    // BE uses the ramp at each right endpoint. Stage-aware RK4 requires
    // the optional pinned upstream overlay; otherwise a variable ramp is rejected.
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    // Exact linear BE macro-window sensitivity, including accepted substep
    // volume/inertial-flow history. Unsupported physics returns {} for FD.
    Matrix volume_jacobian(double t,double h,const PressureWaveform&) const override;
    bool supports_linear_be() const noexcept;
    // Expanded BE supports independent atrial/ventricular/cosine elastance
    // and native R/L/K branches with optional unilateral momentum constraint.
    // The eliminated linear tangent remains restricted to passive linear physics.
    bool supports_full_field_be() const noexcept;
    // One native BE substep, no subcycling. All native nodal pressures are
    // internal trial variables x (mmHg), external port commands are Pa.
    // Actual native discrete residual and inward integrated volume; pure.
    linearization::DomainBlock linearize_be(double t,double h,const Vector& x_mmhg,
                                            const Vector& port_pa) const;
    // Expanded [p_mmHg, v_mL, q_mL_s] for every native BE substep.
    // Fixed accepted history, bounded macro-window; no local time integration.
    FullFieldInitial field_initial(double t,double h)const override;
    FullFieldErrorState accepted_error_state()const override;
    linearization::DomainActions field_linearization(double t,double h,const Vector& x,const PressureWaveform&)const override;
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform&)override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    void validate_checkpoint_time(double t) const override;
    const eon::cardio::State& state() const noexcept { return state_; }
    double storage_change_m3() const;
    // Diagnostic only: accepted native grid, zero before first step or after restore.
    std::size_t last_native_substeps() const noexcept { return last_substeps_; }
    // Net inflow from all external sources OTHER than the coupling ports.
    double other_external_inward_m3() const noexcept { return external_; }
private:
    eon::cardio::Config cfg_;
    eon::cardio::State state_;
    std::vector<std::size_t> ports_;
    std::vector<std::vector<std::pair<std::size_t,double>>> crossings_;
    std::vector<std::pair<std::size_t,double>> other_crossings_;
    std::string identity_;
    double max_h_, initial_volume_, supplied_ = 0, external_ = 0, time_ = 0;
    std::size_t last_substeps_=0;
};
} // namespace eon::cardio::coupling
