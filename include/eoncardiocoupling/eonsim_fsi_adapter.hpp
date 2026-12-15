#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <eoncardiocoupling/full_field.hpp>
#include <eoncardiocoupling/fsi_field_partition.hpp>
#include <eonsim/fsi.hpp>
#include <filesystem>
#include <functional>
#include <memory>
#include <optional>

namespace eon::cardio::coupling {
// Explicit positive column and row reference magnitudes, in the native
// variable and residual units of each independent equation group.
// No universal scale or convergence tolerance is implied.
struct NativeFsiScalePair { double variable=0.,residual=0.; };
struct NativeFsiFieldScales {
    NativeFsiScalePair fluid_velocity,fluid_pressure,mesh_displacement,solid_velocity;
};
enum class NativeFsiSparseInverse { none,petsc_lu,native_fieldsplit };
// Snapshot of one frozen, owner-thread sparse inverse receipt. Counters
// describe successful work only; no factorization is triggered by reading.
// Storage counts are payload bytes, not allocator/PC/factor/peak RSS memory.
struct NativeFsiSparseInverseStats {
    NativeFsiSparseInverse policy=NativeFsiSparseInverse::none;
    std::size_t unknowns=0,nnz=0,csr_payload_bytes=0,dense_payload_bytes=0;
    std::size_t setups=0,solves=0,last_iterations=0,total_iterations=0;
    double setup_seconds=0.,solve_seconds=0.,last_true_residual=0.;
};
struct NativeFsiFieldActions {
    Vector state;
    std::vector<eonsim::FsiExternalFieldKind> field_kinds;
    int accepted_step=0;
    double start_s=0.,dt_s=0.;
    linearization::DomainActions actions;
    // Empty for exact-only or dense actions; shares the solve_A receipt's
    // lifetime. Query on the PETSc owner thread, before finalization.
    std::function<NativeFsiSparseInverseStats()> sparse_inverse_stats;
    // Freeze these scales once at the window predictor and reuse during
    // Newton and line search. Does not accept the field or rerun assembly.
    FullFieldInitial scaled_initial(const NativeFsiFieldScales&) const;
    // Native independent row groups, in canonical storage order.
    linearization::FsiFieldPartition field_partition() const;
};
// Native MPI-collective, ordered fixed/fixed-normal ALE pressure ports.
// BE, variable-step BDF2 and generalized-alpha discrete transport histories.
// Optional moving-plane axes are immutable runtime config fields, and native
// checkpoint signatures bind them. Normal translation is not supported.
// Every clone owns an independent accepted-generation descriptor. Existing
// native checkpoint roots are immutable; each candidate writes a new root.
// All communicator ranks must execute the same Coupler sequence and use
// parallel_models=1. Caller owns MPI/PETSc initialization and communicator.
class EonSimFsiAdapter final : public Model {
public:
    EonSimFsiAdapter(MPI_Comm comm,std::shared_ptr<const eonsim::MeshPartition> mesh,
                     eonsim::Config config,int port_tag,std::filesystem::path workspace);
    EonSimFsiAdapter(MPI_Comm comm,std::shared_ptr<const eonsim::MeshPartition> mesh,
                     eonsim::Config config,std::vector<int> port_tags,std::filesystem::path workspace);
    std::size_t port_count() const noexcept override;
    // Capability of the bounded native reference, not a distributed backend.
    bool supports_external_fields() const noexcept;
    const std::vector<int>& port_tags() const noexcept;
    bool supports_parallel_trials() const noexcept override {return false;}
    std::unique_ptr<Model> clone() const override;
    Vector advance(double t,double h,const Vector& pressure_pa) override;
    Vector advance_waveform(double t,double h,const PressureWaveform&) override;
    // Explicit, nonempty reduced candidate at held port pressure. Rechecks
    // the native residual and physical acceptance path, without inner SNES.
    // Single rank, fixed ports, BE only. Call on a trial clone when coupling.
    // Success changes the local accepted generation; failure does not.
    Vector accept_fields(double t,double h,const Vector& pressure_pa,const Vector& state);
    // A same-workspace checkpoint references a concrete immutable native
    // generation. It is not portable across partitions or MPI rank counts.
    // All ranks must load the same complete Coupler checkpoint.
    // Optional exact fixed/fixed-normal time-map derivative; enable the runtime flag
    // cfg.fsi.external_exact_port_tangent for bounded reference problems.
    // Read-only, dense single-rank fixed-port BE reference in the native
    // independent field coordinates. Empty state selects accepted history.
    // No inner solve, no new checkpoint generation, no committed mutation.
    eonsim::FsiExternalFieldEvaluation evaluate_fields(double t,double h,const Vector& pressure_pa,
        const Vector& state={},bool assess_convergence=false,bool sparse_tangent=false) const;
    // When requested, convergence uses native SolverConfig and accepted-field
    // predictor at the same prescribed pressure. No physical-step acceptance.
    // Frozen exact A/B/C/D products, with their candidate and clock.
    // Owns the dense reference data; deliberately provides no solve_A.
    // Same limitations as evaluate_fields; not a FullFieldModel.
    // The explicit reference_inverse option supplies a lazy dense A inverse
    // for the optional outer reference PC. The default has no solve_A.
    NativeFsiFieldActions evaluate_field_actions(double t,double h,const Vector& pressure_pa,
        const Vector& state={},bool reference_inverse=false) const;
    // Read-only exact sparse A with dense port blocks. Opt-in PETSc AIJ/MUMPS
    // inverse is a bounded serial reference PC; exact A is never replaced.
    // The caller must retain PETSc initialization until all action receipts
    // are destroyed and execute their callbacks on the owner thread.
    NativeFsiFieldActions evaluate_sparse_field_actions(double t,double h,const Vector& pressure_pa,
        const Vector& state={},bool petsc_inverse=false) const;
    NativeFsiFieldActions evaluate_sparse_field_actions(double t,double h,const Vector& pressure_pa,
        const Vector& state,NativeFsiSparseInverse) const;
    Matrix trial_volume_jacobian() const override {return trial_jacobian_;}
    double trial_tangent_residual() const noexcept {return trial_tangent_residual_;}
    std::size_t trial_tangent_action_calls() const noexcept {return trial_action_calls_;}
    std::size_t trial_tangent_pc_calls() const noexcept {return trial_pc_calls_;}
    std::size_t trial_tangent_iterations() const noexcept {return trial_iterations_;}
    std::string checkpoint() const override;
    void restore_checkpoint(const std::string&) override;
    void validate_checkpoint_time(double t) const override;
    double time_s() const noexcept{return time_;}
    int accepted_step() const noexcept{return step_;}
    const std::filesystem::path& checkpoint_directory()const noexcept{return checkpoint_;}
    // Legacy single-port accessor; empty for multiport domains.
    const std::optional<eonsim::FsiExternalExchange>& exchange()const noexcept{return exchange_;}
    const std::vector<eonsim::FsiExternalExchange>& exchanges()const noexcept{return exchanges_;}
private:
    Vector advance_impl(double t,double h,const PressureWaveform&,const Vector* external_state);
    struct Context;
    std::shared_ptr<Context> ctx_;
    double time_=0;
    int step_=0;
    std::filesystem::path checkpoint_;
    std::optional<eonsim::FsiExternalExchange> exchange_;
    std::vector<eonsim::FsiExternalExchange> exchanges_;
    Matrix trial_jacobian_;
    double trial_tangent_residual_=0.;
    std::size_t trial_action_calls_=0,trial_pc_calls_=0,trial_iterations_=0;
};

// Operator storage and optional local inverse are solver choices, not
// accepted-state physics. The original bool constructor remains compatible.
enum class NativeFsiFieldOperator { dense_exact, dense_reference_lu, sparse_exact, sparse_petsc_lu,
                                    sparse_native_fieldsplit };
// Explicit opt-in FullFieldModel bridge. Single-rank fixed-port held-pressure
// BE reference; exact dense or CSR actions, optional bounded local inverse.
// No adaptive endpoint error state or distributed nonlinear capability.
class EonSimFsiFullFieldAdapter final : public FullFieldModel {
public:
    EonSimFsiFullFieldAdapter(const EonSimFsiAdapter&,NativeFsiFieldScales,bool reference_inverse=false);
    EonSimFsiFullFieldAdapter(const EonSimFsiAdapter&,NativeFsiFieldScales,NativeFsiFieldOperator);
    std::size_t port_count()const noexcept override;
    bool supports_parallel_trials()const noexcept override{return false;}
    std::unique_ptr<Model> clone()const override;
    Vector advance(double,double,const Vector&)override;
    FullFieldInitial field_initial(double t,double h)const override;
    linearization::DomainActions field_linearization(double t,double h,const Vector&,
                                                      const PressureWaveform&)const override;
    Vector accept_field(double t,double h,const Vector&,const PressureWaveform&)override;
    std::string checkpoint()const override;
    void restore_checkpoint(const std::string&)override;
    void validate_checkpoint_time(double t)const override;
    const EonSimFsiAdapter& native()const noexcept;
    // The numerical policy is independent of the serialized physical state.
    NativeFsiFieldOperator operator_policy()const noexcept{return operator_policy_;}
private:
    std::unique_ptr<Model> native_;
    NativeFsiFieldScales scales_;
    NativeFsiFieldOperator operator_policy_=NativeFsiFieldOperator::dense_exact;
};
}
