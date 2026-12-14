#pragma once
#include <eoncardiocoupling/full_field.hpp>
#include <eoncardio1d/CoupledNetwork.hpp>

namespace eon::cardio::coupling {
// Optional bridge to the real nonlinear finite-volume 1D solver. Requires
// the pinned upstream accepted-state overlay; see patches/cardio1d-state-2515d1f1.patch.
// The native port ordering is exposed unchanged; only signs are converted.
// Held static pressure or midpoint-sampled subwindow ramp. No claim of
// high-order temporal convergence or unsupported viscoelastic traction.
// A finite-difference qualification receipt, not an analytic Jacobian.
struct Cardio1DWindowSensitivity {
    struct Column {
        Vector inward_volume, pressure_work;
        std::vector<eon::cardio1d::VesselSnapshot> fields;
        double inventory=0.;
        // Largest observed discrepancy between h_p and h_p/2 differences.
        double exchange_difference=0., inventory_difference=0.;
        double area_difference=0., flow_difference=0., previous_area_difference=0., work_difference=0.;
    };
    std::vector<Column> columns;
    std::size_t primal_substeps=0;
};
class Cardio1DAdapter final : public FullFieldModel {
public:
    explicit Cardio1DAdapter(std::unique_ptr<eon::cardio1d::CoupledNetwork>,
        double cfl_fraction=0.8, std::size_t max_substeps=10000, bool window_tangent=false);
    std::size_t port_count() const noexcept override;
    std::unique_ptr<Model> clone() const override;
    Vector advance(double t,double h,const Vector& p) override;
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    // Single-step characteristic tangent, or opt-in held/ramp single-vessel window
    // derivative on supported differentiable branches. Other windows use FD.
    Matrix trial_volume_jacobian() const override {return trial_jacobian_;}
    // Independent centered full-window replay at two perturbation sizes.
    // Starts every evaluation from the same accepted network, including
    // viscoelastic history; does not populate the production trial Jacobian.
    // Rejects changes in accepted substep count (not a limiter smoothness proof).
    Cardio1DWindowSensitivity window_sensitivity_reference(double t,double h,
        const PressureWaveform&,const Vector& pressure_steps_pa) const;
    std::size_t last_native_substeps() const noexcept {return last_substeps_;}
    // Fixed initial-CFL grid, arterial/venous network; all A then all Q per substep.
    FullFieldInitial field_initial(double t,double h)const override;
    FullFieldErrorState accepted_error_state()const override;
    linearization::DomainActions field_linearization(double t,double h,const Vector& x,const PressureWaveform&)const override;
    Vector accept_field(double t,double h,const Vector& x,const PressureWaveform&)override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    void validate_checkpoint_time(double t) const override;
    const eon::cardio1d::CoupledNetwork& network() const noexcept { return *net_; }
    const Vector& last_inward_pressure_work_j() const noexcept {return last_work_;}
private:
    std::unique_ptr<eon::cardio1d::CoupledNetwork> net_;
    double cfl_; std::size_t max_substeps_;
    bool window_tangent_;
    Vector advance_linearized_ramp(double t,double h,const PressureWaveform&);
    Vector last_work_;
    Matrix trial_jacobian_;
    std::size_t last_substeps_=0;
};
}
