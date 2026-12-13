#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <eoncardio1d/CoupledNetwork.hpp>

namespace eon::cardio::coupling {
// Optional bridge to the real nonlinear finite-volume 1D solver. Requires
// the pinned upstream accepted-state overlay; see patches/cardio1d-state-2515d1f1.patch.
// The native port ordering is exposed unchanged; only signs are converted.
// Held static pressure or midpoint-sampled subwindow ramp. No claim of
// high-order temporal convergence or unsupported viscoelastic traction.
class Cardio1DAdapter final : public Model {
public:
    explicit Cardio1DAdapter(std::unique_ptr<eon::cardio1d::CoupledNetwork>,
        double cfl_fraction=0.8, std::size_t max_substeps=10000);
    std::size_t port_count() const noexcept override;
    std::unique_ptr<Model> clone() const override;
    Vector advance(double t,double h,const Vector& p) override;
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    void validate_checkpoint_time(double t) const override;
    const eon::cardio1d::CoupledNetwork& network() const noexcept { return *net_; }
    const Vector& last_inward_pressure_work_j() const noexcept {return last_work_;}
private:
    std::unique_ptr<eon::cardio1d::CoupledNetwork> net_;
    double cfl_; std::size_t max_substeps_;
    Vector last_work_;
};
}
