#pragma once
#include <eoncardiocoupling/distributed_reduced.hpp>
#include <filesystem>

namespace eon::cardio::coupling {
// One physical domain per MPI team. Construct collectively before making
// native models. Borrow world; own the split communicators until destruction.
// Models must be destroyed before their team and before PetscFinalize.
class DomainTeam {
public:
    DomainTeam(MPI_Comm world,int color);
    ~DomainTeam();
    DomainTeam(const DomainTeam&)=delete;
    DomainTeam& operator=(const DomainTeam&)=delete;
    MPI_Comm world()const noexcept{return world_;}
    MPI_Comm native()const noexcept{return native_;}
    MPI_Comm leaders()const noexcept{return leaders_;}
    bool leader()const noexcept{return rank_==0;}
    int color()const noexcept{return color_;}
    int rank()const noexcept{return rank_;}
private:
    MPI_Comm world_=MPI_COMM_NULL,native_=MPI_COMM_NULL,leaders_=MPI_COMM_NULL;
    int color_=0,rank_=0;
};
struct TeamNewtonOptions {
    double abs_flow_tol=1e-12,rel_flow_tol=1e-8;
    double pressure_scale_pa=1e4,flow_scale_m3_s=1e-4,fd_relative_step=1e-6;
    double linear_relative_tol=1e-10;
    std::size_t max_iterations=24,max_backtracks=16,restart=30,max_linear_iterations=300;
    bool analytic_jacobian=true;
    Waveform waveform=Waveform::held;
    // Empty: distributed Jacobi. Otherwise FULL Schur with FGMRES;
    // all ranks supply the same retained global junction IDs.
    std::vector<std::size_t> schur_retained_junctions;
};
struct TeamStepReport {
    double start_s=0.,end_s=0.,max_junction_flow_residual=0.;
    Vector local_pressure_pa,local_inward_volume_m3;
    std::size_t newton_iterations=0,model_trials=0,linear_iterations=0,matvecs=0;
    std::size_t schur_pc_applications=0;
};
// Collective transactional condensed interface Newton. Each rank holds
// only its native team's model, local port pressures and port-to-global
// map. Only leaders participate in the distributed outer Krylov solve;
// the native team's collective trials are completed before that solve.
// Caller must use the SAME collective model contract on all team ranks.
// No cross-team calls from model callbacks, and no arbitrary asynchronous
// failure recovery inside a native backend collective.
class TeamCoupler {
public:
    TeamCoupler(const DomainTeam&,std::unique_ptr<Model>,
                std::size_t global_junctions,std::vector<std::size_t> local_port_map,
                Vector initial_local_pressure_pa,double initial_time_s=0.);
    ~TeamCoupler();
    TeamCoupler(const TeamCoupler&)=delete;
    TeamCoupler& operator=(const TeamCoupler&)=delete;
    const Model& model()const noexcept;
    const Vector& local_pressure_pa()const noexcept;
    double time_s()const noexcept;
    TeamStepReport step(double h,const TeamNewtonOptions& = {});
    // Collective same-world/same-team/same-partition checkpoint generation.
    // The directory must be new, on a filesystem visible to every rank.
    // Native model checkpoint data (e.g. FSI HDF5) must remain available
    // under the backend's original checkpoint root. This does not copy it.
    // A COMPLETE marker is published last; partial generations are rejected.
    void save_checkpoint(const std::filesystem::path& generation) const;
    // Restore all model states, time and pressure atomically in memory.
    // Failure on any rank leaves the entire accepted state unchanged.
    void load_checkpoint(const std::filesystem::path& generation);
private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
}
