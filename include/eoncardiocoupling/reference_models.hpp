#pragma once
#include <eoncardiocoupling/coupling.hpp>

namespace eon::cardio::coupling {
// Verification models, not substitutes for patient-specific solvers.
class Resistor final : public Model {
public:
    Resistor(double resistance_pa_s_m3, double reservoir_pa);
    std::size_t port_count() const noexcept override { return 1; }
    std::unique_ptr<Model> clone() const override { return std::make_unique<Resistor>(*this); }
    Vector advance(double t, double h, const Vector& p) override;
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    Matrix volume_jacobian(double,double,const PressureWaveform&) const override;
    double reservoir_volume_m3() const noexcept { return reservoir_volume_; }
private:
    double r_, reservoir_, reservoir_volume_ = 0;
};
// R-C-R with a fixed distal reservoir, backward Euler storage update.
class Windkessel final : public Model {
public:
    Windkessel(double proximal_r, double compliance_m3_pa, double distal_r,
               double distal_pressure_pa, double initial_pressure_pa);
    std::size_t port_count() const noexcept override { return 1; }
    std::unique_ptr<Model> clone() const override { return std::make_unique<Windkessel>(*this); }
    Vector advance(double t, double h, const Vector& p) override;
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    double pressure_pa() const noexcept { return pressure_; }
    double storage_change_m3() const noexcept { return c_*(pressure_-initial_); }
    Matrix volume_jacobian(double,double,const PressureWaveform&) const override;
    double reservoir_volume_m3() const noexcept { return reservoir_volume_; }
private:
    double rp_, c_, rd_, distal_, initial_, pressure_, reservoir_volume_ = 0;
};
// Linearized inviscid 1D wave equations on a uniform tube, conservative
// first-order characteristic upwind, pressure BCs at both ends, CFL subcycling.
// Port 0: proximal end; port 1: distal end. Both signs point INTO the tube.
class LinearTube final : public Model {
public:
    LinearTube(double length_m, double area_m2, double density_kg_m3,
               double wave_speed_m_s, std::size_t cells, double initial_pressure_pa,
               double initial_forward_flow_m3_s = 0, double cfl = 0.9);
    std::size_t port_count() const noexcept override { return 2; }
    std::unique_ptr<Model> clone() const override { return std::make_unique<LinearTube>(*this); }
    Vector advance(double t, double h, const Vector& p) override;
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    Vector cell_pressure_pa() const;
    Vector cell_forward_flow_m3_s() const;
    double storage_change_m3() const;
    double characteristic_impedance() const noexcept { return z_; }
private:
    double dx_, speed_, z_, compliance_per_length_, initial_, cfl_;
    Vector plus_, minus_;
};
// Two resistive ports feeding a compliant chamber. Optional ideal valves and
// periodic elastance form a deliberately simplified pump for closed-loop tests.
class Chamber final : public Model {
public:
    Chamber(double rin,double rout,double emin,double emax,double period_s,
            double initial_volume_m3,double unstressed_volume_m3=0,
            double external_pressure_pa=0,bool valves=false);
    std::size_t port_count() const noexcept override{return 2;}
    std::unique_ptr<Model> clone() const override{return std::make_unique<Chamber>(*this);}
    Vector advance(double,double,const Vector&) override;
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    double volume_m3() const noexcept{return volume_;}
    double pressure_pa(double time) const;
private:
    double rin_,rout_,emin_,emax_,period_,initial_,v0_,external_,volume_;
    bool valves_;
    double elastance(double) const;
};
} // namespace eon::cardio::coupling
