#pragma once
#include <eoncardiocoupling/reduced_operator.hpp>

namespace eon::cardio::coupling {
struct FullFieldInitial {
    Vector state, variable_scale, residual_scale;
};
// Stable endpoint observables in native units and positive reference scales.
// Unlike the macro-window unknown vector, this shape is independent of h.
struct FullFieldErrorState { Vector values, scale; };

// A backend exposes equations at arbitrary candidate fields, with the
// accepted history frozen. No converged internal advance is allowed in
// field_linearization or accept_field. Eliminated constitutive variables
// may be reconstructed algebraically on acceptance. This opt-in API is
// intentionally distinct from the already-condensed Model::advance.
class FullFieldModel : public Model {
public:
    virtual FullFieldInitial field_initial(double t,double h)const=0;
    // Opt-in physical endpoint error control. Unsupported backends fail
    // closed rather than silently reducing a field estimator to pressure only.
    virtual FullFieldErrorState accepted_error_state()const {
        throw std::invalid_argument("Backend has no full-field endpoint error state");
    }
    virtual linearization::DomainActions field_linearization(
        double t,double h,const Vector& state,const PressureWaveform&)const=0;
    // Called on a clone after GLOBAL convergence, never on accepted history.
    virtual Vector accept_field(double t,double h,const Vector& state,
                                const PressureWaveform&)=0;
};

namespace linearization {
// Simultaneous state and pressure unknowns, ordered [x_0,...,x_k,p].
// Applies diag(1/row_scale) J diag(column_scale). Does NOT call solve_A
// in construction, exact action, residual evaluation or correction unpack.
class FullFieldOperator {
    std::vector<DomainActions> domains_;
    std::vector<std::vector<std::size_t>> map_;
    std::vector<std::size_t> offsets_;
    Vector columns_,rows_,residual_;
    std::size_t junctions_=0;
    Vector gather(std::size_t k,const Vector& p)const;
    void scatter(std::size_t k,const Vector& x,Vector& p)const;
    void check(const Vector&)const;
public:
    FullFieldOperator(std::vector<DomainActions>,std::vector<std::vector<std::size_t>>,
        std::size_t junctions,const std::vector<FullFieldInitial>& scales,
        double pressure_scale_pa,double volume_scale_m3);
    std::size_t size()const noexcept{return residual_.size();}
    std::size_t state_size()const noexcept{return offsets_.back();}
    const Vector& residual()const noexcept{return residual_;}
    Vector apply(const Vector& scaled_direction)const;
    NewtonCorrection correction(const Vector& scaled_direction)const;
    // Small retained-interface reference PC only. Uses approximate solve_A
    // actions for the block inverse and factors the resulting dense Schur
    // matrix. Does NOT replace the exact full operator or nonlinear residual.
    // The returned callback borrows this operator until it is destroyed.
    LinearAction block_preconditioner(std::size_t max_junctions=256)const;
};
enum class FullFieldLinearSolver { dense_reference,petsc_fgmres };
struct FullFieldLinearOptions {
    FullFieldLinearSolver method=FullFieldLinearSolver::dense_reference;
    bool block_pc=false;
    std::size_t dense_limit=1024,pc_junction_limit=256,restart=50,max_iterations=300;
    double relative_tol=1e-10,absolute_tol=1e-13; // dimensionless scaled rows
};
struct FullFieldLinearResult {
    Vector direction; // scaled simultaneous state/pressure direction
    double true_residual=0.;
    std::size_t iterations=0,matvecs=0,pc_applications=0;
};
FullFieldLinearResult solve_full_field(const FullFieldOperator&,const FullFieldLinearOptions& = {});
}

struct FullFieldOptions {
    linearization::FullFieldLinearOptions linear;
    Waveform waveform=Waveform::held;
    double internal_tol=1e-9,abs_flow_tol=1e-12,rel_flow_tol=1e-8;
    double pressure_scale_pa=1e4,flow_scale_m3_s=1e-4;
    std::size_t max_iterations=24,max_backtracks=16;
};
struct FullFieldAdaptiveOptions {
    double pressure_abs_pa=1.,pressure_rel=1e-4;
    double volume_abs_m3=1e-11,volume_rel=1e-3;
    double field_abs_scaled=1e-5,field_rel=1e-3;
    std::size_t max_retries=12;
};
struct FullFieldReport {
    double start_s=0.,end_s=0.,max_scaled_internal_residual=0.;
    Vector pressure_pa,junction_volume_residual_m3;
    std::vector<Vector> field_state,inward_volume_m3;
    std::size_t newton_iterations=0,evaluations=0,linear_iterations=0,matvecs=0,pc_applications=0;
    // Paired per successful Newton correction in the scaled global system:
    // ||-R||_2 and ||J delta + R||_2, in the same order. Adaptive reports
    // concatenate coarse, first-half and second-half accepted attempts.
    Vector linear_true_residuals;
    Vector linear_rhs_norms;
    std::size_t rejected_steps=0;
    double estimated_pressure_error=0.,estimated_volume_error=0.,estimated_field_error=0.;
    // In an adaptive report field_state belongs to the accepted second half.
    // The first half has its own layout and is stored separately.
    std::vector<Vector> first_half_field_state;
    double midpoint_s=0.;
    bool adaptive=false;
};

// In-process simultaneous nonlinear Newton, not MPI-distributed fields.
// Owns backend states; all candidate states are accepted together or none.
class FullFieldCoupler {
    std::vector<std::unique_ptr<Model>> models_;
    std::vector<Junction> junctions_;
    std::vector<std::vector<std::size_t>> map_;
    Vector pressure_;
    double time_;
public:
    FullFieldCoupler(std::vector<std::unique_ptr<Model>>,std::vector<Junction>,double time=0.);
    double time_s()const noexcept{return time_;}
    const Vector& pressure_pa()const noexcept{return pressure_;}
    const Model& model(std::size_t i)const{return *models_.at(i);}
    FullFieldReport step(double h,const FullFieldOptions& = {});
    // Recover only from TrialFailure; returns ONE accepted window.
    FullFieldReport step_with_retry(double h,double min_h,const FullFieldOptions& = {},
                                    std::size_t max_retries=12);
    // Step doubling: compare full window to two half windows, including
    // stable endpoint field observables. Accept only the two-half trajectory.
    FullFieldReport step_adaptive(double h,double min_h,const FullFieldOptions& = {},
                                  const FullFieldAdaptiveOptions& = {});
    FullFieldCoupler clone() const;
    // Versioned checkpoint of accepted outer and model states.
    void save_checkpoint(std::ostream&) const;
    void load_checkpoint(std::istream&);
};
}
