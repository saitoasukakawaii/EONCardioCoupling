# COUPLE-VAL-10a1: full-field periodic driver

The standalone header full_field_periodic.hpp adds phase-resolved periodic
convergence for FullFieldCoupler, with the same PeriodicOptions and
PeriodicReport channel semantics as the reduced driver. No production
equations, linear or nonlinear tolerance defaults, or reduced periodic code
are changed.

Each beat starts from a clone of the last accepted full-field system. Each
nominal phase subwindow is indexed from its phase start, and optional pure
step-limit callback bounds every actual attempt (e.g. native CFL). A final
pair of subwindows can be split evenly to avoid a roundoff-sized remainder.
The existing transactional step_with_retry accepts one window at a time.
Volume integrals from accepted windows are summed and divided by the actual
phase duration. The convergence comparison uses phase-end interface pressure,
phase-bin mean inward port flow, and the caller's explicitly declared
physical endpoint channels. Two consecutive comparisons are required by
default; convergence is not inferred from equal cycle-end states.

An integration failure, invalid limiter or state observer failure leaves the
system at the last complete beat. A completed-beat callback runs after commit
and may publish the phase receipt; an I/O failure in that external callback
does not undo a successful numerical beat. The step limiter and observer
must be pure. The observer is responsible for all relevant physical state,
including viscoelastic or valve history where present. No finite phase grid
can prove equality of entire continuous trajectories.

The dependency-free full-field periodic regression uses a sinusoidally
forced implicit two-port coupled system with one compliant pressure state.
It checks a nonconstant periodic orbit, repeat convergence, internal phase
drift despite matching endpoint phase, rollback of a failed second beat,
exact time landing, step limiter and retry, and invalid-limiter rejection.
The ordinary core CMake/CTest and installed-header package include the new
driver. Compilation and runtime results are pending CI.

Next: opt-in native biventricular 0D/1D full-field periodic validation with
coarse arterial/venous FV cells, native CFL bound, independent phase/history
and inventory audit, exact whole-beat checkpoint replay, then inertial
valve and long-run qualification. The manufactured driver test is not that
native validation, a proof of stability, or a clinical/published result.
