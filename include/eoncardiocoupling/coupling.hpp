#pragma once
#include <cstddef>
#include <memory>
#include <iosfwd>
#include <stdexcept>
#include <string>
#include <vector>

namespace eon::cardio::coupling {
using Vector = std::vector<double>;
using Matrix = std::vector<Vector>;
enum class Waveform { held, linear };
enum class LinearSolver { dense, sparse_gmres, petsc_gmres, petsc_reduced };
enum class PetscPreconditioner { jacobi, ilu, interface_schur };
enum class SparsePreconditioner { jacobi, interface_schur };
struct PressureWaveform { Vector start_pa, end_pa; Waveform kind = Waveform::held; };
// All coupling quantities are SI; positive volume enters the model.
inline constexpr double pa_per_mmhg = 133.322387415;
inline constexpr double m3_per_ml = 1e-6;
class TrialFailure : public std::runtime_error {
public: using std::runtime_error::runtime_error;
};

class Model {
public:
    virtual ~Model() = default;
    virtual std::size_t port_count() const noexcept = 0;
    // Collective or thread-affine backends must reject asynchronous model trials.
    virtual bool supports_parallel_trials() const noexcept { return true; }
    // Deep clone: no mutable state may be shared with the original.
    virtual std::unique_ptr<Model> clone() const = 0;
    // Advance this clone from t to t+h using constant port pressures (Pa).
    // Return time-integrated signed inward volume (m^3) for each port, using
    // the same temporal quadrature as the model's storage update.
    // Throw TrialFailure for a recoverable numerical failure.
    virtual Vector advance(double t, double h, const Vector& pressure_pa) = 0;
    // Never silently reduce a requested linear waveform to a held one.
    virtual Vector advance_waveform(double t, double h, const PressureWaveform& p);
    // Optional analytic d(inward volume)/d(end pressure), evaluated on the
    // committed state. Empty means use local finite differences.
    virtual Matrix volume_jacobian(double, double, const PressureWaveform&) const { return {}; }
    // Optional exact derivative of the most recent successful trial on this
    // candidate clone (the exact waveform supplied by Coupler). This is an
    // ephemeral receipt, not accepted history; empty means unavailable.
    // Coupler only queries it on the candidate of the current evaluation,
    // and never asks it to differentiate a different interval or pressure.
    virtual Matrix trial_volume_jacobian() const { return {}; }
    // Versioned, model-specific state AND configuration identity. Unsupported
    // models fail closed, rather than silently writing incomplete checkpoints.
    virtual std::string checkpoint() const;
    virtual void restore_checkpoint(const std::string&);
    // Clock-aware models reject mismatches at construction, trial boundaries
    // and checkpoint save/restore. This check must be local and read-only.
    virtual void validate_checkpoint_time(double) const {}

};
struct Endpoint { std::size_t model, port; };
struct Junction {
    std::string name;
    std::vector<Endpoint> ports;
    double initial_pressure_pa;
};
struct Options {
    double abs_flow_tol = 1e-12; // m^3/s, applied per junction
    double rel_flow_tol = 1e-8;
    double pressure_scale_pa = 1e4;
    double flow_scale_m3_s = 1e-4;
    double fd_relative_step = 1e-6;
    std::size_t max_iterations = 24;
    std::size_t max_backtracks = 16;
    Waveform waveform = Waveform::held;
    // petsc_reduced uses local port responses in MatShell (COMM_SELF).
    // Jacobi stores diagonal contributions only; interface_schur assembles PC only.
    LinearSolver linear_solver = LinearSolver::dense;
    std::size_t parallel_models = 1; // opt-in; model callbacks must be thread-safe
    std::size_t gmres_restart = 30, gmres_max_iterations = 300;
    double gmres_relative_tol = 1e-10;
    bool analytic_jacobian = true;
    PetscPreconditioner petsc_preconditioner = PetscPreconditioner::jacobi;
    SparsePreconditioner sparse_preconditioner = SparsePreconditioner::jacobi;
    // Explicit global junction indices retained in the dense reduced Schur
    // block. Remaining junctions are grouped by graph adjacency into bounded
    // eliminated blocks. Only cross-eliminated-block entries are dropped in PC.
    std::vector<std::size_t> schur_retained_junctions;
    std::size_t schur_interior_block_size = 16, schur_max_retained = 256;
    // Opt-in outer interface inexact Newton, only for iterative solvers.
    bool inexact_newton=false;
    double forcing_max=0.1,forcing_gamma=0.9,forcing_power=1.5;
};
struct StepReport {
    double start_s, end_s;
    Vector pressure_pa;
    std::vector<Vector> inward_volume_m3; // indexed by model and port
    Vector junction_volume_residual_m3;
    std::size_t newton_iterations, trial_evaluations;
    std::size_t rejected_steps = 0;
    std::size_t model_trials = 0;
    std::size_t linear_iterations = 0;
    double estimated_interface_error = 0;
    Vector forcing_targets, achieved_linear_relative_residuals;
    std::size_t inexact_linear_retries=0;
    std::size_t reduced_matvecs=0,reduced_pc_applications=0;
    std::size_t peak_reduced_pc_entries=0;
};

struct AdaptiveOptions {
    double pressure_abs_pa = 1, pressure_rel = 1e-4;
    double volume_abs_m3 = 1e-11, volume_rel = 1e-3;
    std::size_t max_retries = 12;
};
class Coupler {
public:
    Coupler(std::vector<std::unique_ptr<Model>> models,
            std::vector<Junction> junctions, double initial_time_s = 0);
    double time_s() const noexcept { return time_; }
    const Vector& pressure_pa() const noexcept { return pressure_; }
    const Model& model(std::size_t i) const { return *models_.at(i); }
    // Strong exception guarantee for time, pressures and all owned model states.
    StepReport step(double h, const Options& options = {});
    // Retry a failed interval with a smaller h; returns ONE accepted step.
    // No advance occurs if all attempts fail. Caller manages the end horizon.
    StepReport step_with_retry(double h, double min_h, const Options& options = {},
                               std::size_t max_retries = 12);
    Coupler clone() const;
    // Step doubling controls interface pressure/volume error only, not all
    // internal state. Accept the two-half-step trajectory transactionally.
    StepReport step_adaptive(double h, double min_h, const Options& = {},
                             const AdaptiveOptions& = {});
    void save_checkpoint(std::ostream&) const;
    void load_checkpoint(std::istream&);
private:
    std::vector<std::unique_ptr<Model>> models_;
    std::vector<Junction> junctions_;
    std::vector<std::vector<std::size_t>> port_to_junction_;
    Vector pressure_;
    double time_;
};
} // namespace eon::cardio::coupling
