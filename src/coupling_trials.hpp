#pragma once
#include <eoncardiocoupling/coupling.hpp>

namespace eon::cardio::coupling::detail {
using Models = std::vector<std::unique_ptr<Model>>;
using PortMap = std::vector<std::vector<std::size_t>>;

struct Evaluation {
    Models models;
    std::vector<Vector> volumes;
    Vector residual, magnitude;
};

// Every Newton evaluation and local perturbation reads the same committed
// start state. Only the owner of a successful window may publish a candidate.
class WindowTrials {
public:
    WindowTrials(const Models& models, const PortMap& map, const Vector& initial_pressure,
                 double start, double end, const Options& options)
        : models_(models), map_(map), initial_(initial_pressure), start_(start),
          end_(end), h_(end-start), options_(options) {}

    Evaluation evaluate(const Vector& pressure);
    Matrix jacobian(std::size_t model, const Vector& pressure, const Evaluation& base);
    std::size_t evaluations() const noexcept { return evaluations_; }
    std::size_t model_trials() const noexcept { return trials_; }

private:
    struct Trial {
        std::unique_ptr<Model> model;
        Vector volumes;
    };
    PressureWaveform boundary(std::size_t i, const Vector& pressure) const;
    Trial advance(std::size_t i, const PressureWaveform& wave) const;

    const Models& models_;
    const PortMap& map_;
    const Vector& initial_;
    double start_, end_, h_;
    const Options& options_;
    std::size_t evaluations_ = 0, trials_ = 0;
};
} // namespace eon::cardio::coupling::detail
