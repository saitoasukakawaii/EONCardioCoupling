#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <eonsim/fsi.hpp>
#include <filesystem>
#include <memory>
#include <optional>

namespace eon::cardio::coupling {
// Native MPI-collective, single fixed pressure port, BE only.
// Every clone owns an independent accepted-generation descriptor. Existing
// native checkpoint roots are immutable; each candidate writes a new root.
// All communicator ranks must execute the same Coupler sequence and use
// parallel_models=1. Caller owns MPI/PETSc initialization and communicator.
class EonSimFsiAdapter final : public Model {
public:
    EonSimFsiAdapter(MPI_Comm comm,std::shared_ptr<const eonsim::MeshPartition> mesh,
                     eonsim::Config config,int port_tag,std::filesystem::path workspace);
    std::size_t port_count() const noexcept override {return 1;}
    bool supports_parallel_trials() const noexcept override {return false;}
    std::unique_ptr<Model> clone() const override;
    Vector advance(double t,double h,const Vector& pressure_pa) override;
    // Native generation is retained for diagnostics; no full Coupler-level
    // persistence claim until a portable generation manifest is implemented.
    double time_s() const noexcept{return time_;}
    int accepted_step() const noexcept{return step_;}
    const std::filesystem::path& checkpoint_directory()const noexcept{return checkpoint_;}
    const std::optional<eonsim::FsiExternalExchange>& exchange()const noexcept{return exchange_;}
private:
    struct Context;
    std::shared_ptr<Context> ctx_;
    double time_=0;
    int step_=0;
    std::filesystem::path checkpoint_;
    std::optional<eonsim::FsiExternalExchange> exchange_;
};
}
