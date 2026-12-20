#include "coupling_trials.hpp"
#include <algorithm>
#include <cmath>
#include <exception>
#include <future>
#include <utility>

namespace eon::cardio::coupling::detail {
PressureWaveform WindowTrials::boundary(std::size_t i, const Vector& pressure) const {
    PressureWaveform wave;
    wave.kind = options_.waveform;
    wave.start_pa.reserve(map_[i].size());
    wave.end_pa.reserve(map_[i].size());
    for (auto j : map_[i]) {
        if (!std::isfinite(pressure[j])) throw TrialFailure("Nonfinite trial pressure");
        wave.start_pa.push_back(wave.kind == Waveform::held ? pressure[j] : initial_[j]);
        wave.end_pa.push_back(pressure[j]);
    }
    return wave;
}

WindowTrials::Trial WindowTrials::advance(std::size_t i, const PressureWaveform& wave) const {
    auto copy = models_[i]->clone();
    if (!copy || copy->port_count() != map_[i].size())
        throw std::logic_error("Model clone contract violated");
    copy->validate_checkpoint_time(start_);
    Vector volumes;
    try {
        volumes = copy->advance_waveform(start_, h_, wave);
    } catch (const TrialFailure& err) {
        throw TrialFailure("Native trial failed at model " + std::to_string(i) + ": " + err.what());
    }
    if (copy->port_count() != map_[i].size() || volumes.size() != map_[i].size())
        throw std::logic_error("Model trial changed port count or returned incorrect flux vector size");
    copy->validate_checkpoint_time(end_);
    for (double v : volumes)
        if (!std::isfinite(v / h_)) throw TrialFailure("Nonfinite model interface flux");
    return {std::move(copy), std::move(volumes)};
}

Evaluation WindowTrials::evaluate(const Vector& pressure) {
    ++evaluations_;
    Evaluation e;
    e.residual.resize(pressure.size());
    e.magnitude.resize(pressure.size());
    e.models.resize(models_.size());
    e.volumes.resize(models_.size());
    auto take = [&](std::size_t i, Trial trial) {
        for (std::size_t k = 0; k < trial.volumes.size(); ++k) {
            const auto j = map_[i][k];
            const double q = trial.volumes[k] / h_;
            e.residual[j] += q;
            e.magnitude[j] += std::abs(q);
            if (!std::isfinite(e.residual[j]) || !std::isfinite(e.magnitude[j]))
                throw TrialFailure("Nonfinite junction flux sum");
        }
        e.models[i] = std::move(trial.model);
        e.volumes[i] = std::move(trial.volumes);
    };
    for (std::size_t first = 0; first < models_.size();) {
        const auto count = std::min(options_.parallel_models, models_.size() - first);
        trials_ += count;
        if (count == 1) {
            take(first, advance(first, boundary(first, pressure)));
        } else {
            std::vector<std::future<Trial>> jobs;
            jobs.reserve(count);
            for (std::size_t i = first; i < first + count; ++i) {
                jobs.push_back(std::async(std::launch::async, [this, i, &pressure] {
                    return advance(i, boundary(i, pressure));
                }));
            }
            // Reduce in model order. A recoverable failure must not hide a
            // concurrent contract violation and cause an unsafe retry.
            std::exception_ptr retry;
            for (std::size_t k = 0; k < count; ++k) {
                try {
                    take(first + k, jobs[k].get());
                } catch (const TrialFailure&) {
                    if (!retry) retry = std::current_exception();
                }
            }
            if (retry) std::rethrow_exception(retry);
        }
        first += count;
    }
    return e;
}

Matrix WindowTrials::jacobian(std::size_t i, const Vector& pressure, const Evaluation& base) {
    const auto wave = boundary(i, pressure);
    if (options_.analytic_jacobian) {
        auto jac = models_[i]->volume_jacobian(start_, h_, wave);
        if (jac.empty()) jac = base.models[i]->trial_volume_jacobian();
        if (!jac.empty()) return jac;
    }

    // Only perturb this model. For a ramp the committed start stays fixed.
    const auto m = wave.end_pa.size();
    Matrix jac(m, Vector(m));
    for (std::size_t k = 0; k < m; ++k) {
        const double dp = options_.fd_relative_step *
                          std::max(options_.pressure_scale_pa, std::abs(wave.end_pa[k]));
        std::string reasons;
        bool ok = false;
        for (double sign : {1., -1.}) {
            auto test = wave;
            test.end_pa[k] += sign * dp;
            if (test.kind == Waveform::held) test.start_pa[k] = test.end_pa[k];
            const double delta = test.end_pa[k] - wave.end_pa[k];
            try {
                if (!std::isfinite(delta) || delta == 0 || !std::isfinite(test.end_pa[k]))
                    throw TrialFailure("unrepresentable perturbation");
                ++trials_;
                const auto v = advance(i, test).volumes;
                for (std::size_t l = 0; l < m; ++l) {
                    jac[l][k] = (v[l] - base.volumes[i][l]) / delta;
                    if (!std::isfinite(jac[l][k])) throw TrialFailure("nonfinite derivative");
                }
                ok = true;
                break;
            } catch (const TrialFailure& err) {
                reasons += sign > 0 ? " +: " : " -: ";
                reasons += err.what();
            }
        }
        if (!ok)
            throw TrialFailure("Both local finite-difference perturbations failed at model " +
                               std::to_string(i) + " port " + std::to_string(k) + ":" + reasons);
    }
    return jac;
}
} // namespace eon::cardio::coupling::detail
