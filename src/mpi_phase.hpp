#pragma once
#include <eoncardiocoupling/coupling.hpp>
#include <mpi.h>
#include <exception>
#include <stdexcept>

namespace eon::cardio::coupling::detail {
struct PeerErrors {
    const char* trial;
    const char* configuration;
    const char* fatal;
};

// The callback must be rank-local or honor its own collective protocol.
// Vote before the next collective so that every caller makes the same
// retry decision, even when ranks encounter different errors.
template<class F>
void mpi_phase(MPI_Comm comm, F&& f, void (*check)(int), PeerErrors peer) {
    enum Severity { success, trial, configuration, fatal };
    int local = success, global = success;
    std::exception_ptr error;
    try { f(); }
    catch (const TrialFailure&) { error = std::current_exception(); local = trial; }
    catch (const std::invalid_argument&) { error = std::current_exception(); local = configuration; }
    catch (...) { error = std::current_exception(); local = fatal; }
    check(MPI_Allreduce(&local, &global, 1, MPI_INT, MPI_MAX, comm));
    if (global == success) return;
    if (local == global && error) std::rethrow_exception(error);
    if (global == trial) throw TrialFailure(peer.trial);
    if (global == configuration) throw std::invalid_argument(peer.configuration);
    throw std::runtime_error(peer.fatal);
}
}
