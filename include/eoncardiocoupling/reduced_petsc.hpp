#pragma once
#include <eoncardiocoupling/reduced_operator.hpp>
#include <map>

namespace eon::cardio::coupling::linearization {

enum class ReducedKrylov { gmres, fgmres };
enum class ReducedPC { none, jacobi, interface_schur, custom };

// The approximate matrix is supplied independently by the caller; it is
// never obtained by probing the exact matrix-free operator. Row i contains
// (global column, coefficient) entries in m^3/Pa.
using ReducedSparseMatrix=std::vector<std::map<std::size_t,double>>;
struct ReducedPetscOptions {
    ReducedKrylov method=ReducedKrylov::gmres;
    ReducedPC preconditioner=ReducedPC::none;
    double relative_tol=1e-10, absolute_tol_m3=1e-15;
    std::size_t restart=30, max_iterations=300;
    ReducedSparseMatrix approximate;
    std::vector<std::size_t> schur_retained_junctions;
    std::size_t schur_interior_block_size=16, schur_max_retained=256;
    // Variable/nonlinear PC application is allowed ONLY with FGMRES.
    // The exact operator itself must still be fixed and linear.
    LinearAction custom_inverse;
};
struct ReducedPetscResult {
    NewtonCorrection correction;
    BlockResidual full_residual;
    double true_reduced_residual_m3=0.;
    std::size_t iterations=0, matvecs=0, pc_applications=0;
    std::size_t schur_blocks=0, schur_dropped_entries=0;
};

// Available in PETSc-enabled builds. The public header does not expose PETSc
// types. Caller owns PETSc initialization and the frozen domain callbacks.
// Replicated/owner-thread interface (PETSC_COMM_SELF), NOT MPI ownership.
bool reduced_petsc_available() noexcept;
ReducedPetscResult solve_reduced_petsc(const ReducedOperator&,
                                      const ReducedPetscOptions& = {});
}
