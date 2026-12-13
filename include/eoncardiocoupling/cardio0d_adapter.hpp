#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <eoncardio0d/cardio.hpp>
#include <utility>

namespace eon::cardio::coupling {
// Adapter for EONCardio0D Network::step, using prescribed-pressure nodes as ports.
// Network states are copied, not restarted, during coupling trials.
class Cardio0DAdapter final : public Model {
public:
    Cardio0DAdapter(eon::cardio::Config cfg, std::vector<std::string> pressure_ports,
                    double max_substep_s);
    std::size_t port_count() const noexcept override { return ports_.size(); }
    std::unique_ptr<Model> clone() const override { return std::make_unique<Cardio0DAdapter>(*this); }
    Vector advance(double t, double h, const Vector& pressure_pa) override;
    const eon::cardio::State& state() const noexcept { return state_; }
    double storage_change_m3() const;
    // Net inflow from all external sources OTHER than the coupling ports.
    double other_external_inward_m3() const noexcept { return external_; }
private:
    eon::cardio::Config cfg_;
    eon::cardio::State state_;
    std::vector<std::size_t> ports_;
    std::vector<std::vector<std::pair<std::size_t,double>>> crossings_;
    std::vector<std::pair<std::size_t,double>> other_crossings_;
    double max_h_, initial_volume_, supplied_ = 0, external_ = 0, time_ = 0;
};
} // namespace eon::cardio::coupling
