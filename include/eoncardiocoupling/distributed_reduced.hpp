#pragma once
#include <eoncardiocoupling/reduced_petsc.hpp>
#include <mpi.h>
#include <utility>

namespace eon::cardio::coupling::linearization {

// Collective outer interface solve, with each domain owned by exactly one
// participating rank. Domain callbacks must be local (no collective calls
// on this communicator). All ranks agree on scalar options; local diagonal
// contributions are intentionally rank-local. No replicated global matrix,
// pressure vector or domain list is required.
struct DistributedPCEntry {std::size_t row=0,col=0;double value=0.;};
struct DistributedReducedOptions {
    ReducedKrylov method=ReducedKrylov::gmres;
    double relative_tol=1e-10,absolute_tol_m3=1e-15;
    std::size_t restart=30,max_iterations=300;
    bool jacobi=false;
    // Explicit approximate diagonal contributions, including any repeated
    // port mapping contributions. The solver sums by global junction id.
    std::vector<std::pair<std::size_t,double>> diagonal_contributions;
    // Optional distributed FULL Schur preconditioner. FGMRES required.
    // Identical retained IDs on all ranks; disjoint interior is the complement.
    // Entries are local domain contributions to P, not to the exact MatShell.
    std::vector<std::size_t> schur_retained_junctions;
    std::vector<DistributedPCEntry> approximate_contributions;
};
struct DistributedReducedResult {
    std::size_t first_junction=0;
    Vector owned_pressure_pa,owned_junction_residual_m3;
    std::vector<Vector> local_state,local_internal_residual;
    // Local domain port corrections in the supplied map order, including aliases.
    std::vector<Vector> local_port_pressure_pa;
    double global_true_residual_m3=0.,global_full_junction_residual_m3=0.;
    std::size_t iterations=0,matvecs=0,local_pressure_slots=0;
    std::size_t schur_pc_applications=0,local_pc_nonzeros=0;
};

// Available only when built with EON_COUPLING_PETSC=ON.
// Caller initializes PETSc and owns the communicator and local callbacks.
DistributedReducedResult solve_distributed_reduced_petsc(
    MPI_Comm comm,std::size_t global_junctions,
    const std::vector<DomainActions>& local_domains,
    const std::vector<std::vector<std::size_t>>& local_port_map,
    const DistributedReducedOptions& = {});
}
