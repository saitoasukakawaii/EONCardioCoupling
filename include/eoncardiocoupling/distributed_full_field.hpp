#pragma once
#include <eoncardiocoupling/full_field.hpp>
#include <mpi.h>

namespace eon::cardio::coupling::linearization {
enum class FullFieldSchurPC { none, rank_block_jacobi, gamg };
struct DistributedFullFieldOptions {
    double pressure_scale_pa=1e4,volume_scale_m3=1e-6;
    double relative_tol=1e-10,absolute_tol=1e-13;
    std::size_t restart=50,max_iterations=300,max_pc_ports_per_domain=64;
    FullFieldSchurPC pc=FullFieldSchurPC::none;
};
struct DistributedFullFieldResult {
    std::size_t first_junction=0,global_dofs=0,local_state_dofs=0,local_pressure_slots=0;
    Vector owned_pressure_pa,owned_junction_residual_m3;
    std::vector<Vector> local_state,local_port_pressure_pa,local_internal_residual;
    double true_scaled_residual=0.;
    std::size_t iterations=0,matvecs=0,pc_applications=0,local_schur_nonzeros=0;
};
// One or more complete, rank-local domains per rank; empty ranks allowed.
// Each pressure is owned once. State DOFs remain on the domain owner.
// The exact scaled full MatShell never calls solve_A. Only the optional
// distributed sparse Schur PC uses approximate local inverse actions.
// All callbacks are rank-local, no communicator collectives inside them.
// This is a frozen linear solve, not a distributed nonlinear state driver.
DistributedFullFieldResult solve_distributed_full_field_petsc(
    MPI_Comm,std::size_t global_junctions,
    const std::vector<DomainActions>& local_domains,
    const std::vector<std::vector<std::size_t>>& local_port_map,
    const std::vector<FullFieldInitial>& local_scales,
    const DistributedFullFieldOptions& = {});
}
