# COUPLE-VAL-08c1/c2: inertial valve and signed quadratic BE branch

Stacked on VAL-08b; neither predecessor acceptance is bypassed. For each
native BE branch use a=L/dt, d=R+a and z=dp+a*q_old. The expanded momentum
residual is d*q+K*q*abs(q)-z, with z replaced by max(0,z) for unilateral
branches. Select the active set at the Newton candidate, with closure at
z=0 as in native BE. The diagonal is d+2*K*abs(q); the derivative of z
contains both pressure and the predecessor-flow direction. The chronological
PC adds the predecessor inertial term only on conducting branches.
The independently eliminated native flow uses the stable signed quadratic
root. Closed valves have exact-zero accepted flow; canonicalized fields
are re-audited and used for accepted exchange and external-supply ledgers.

The legacy nodal residual and analytic reduced tangent stay passive-linear;
nonlinear reduced native advances still use the existing FD fallback.
Pressure-dependent viscosity, RK4, dynamic leaflets and other unsupported
laws remain fail-closed.

The dependency-free C++17 test covers 1080 deterministic coefficient/drive
combinations and 1026 off-kink directional checks. The exact source blobs
were compiled and run locally with -Wall -Wextra -Wpedantic -Werror:
max polynomial residual 5.68434e-14, max directional difference 3.51324e-09.
This is a branch test, not native coupled execution. The native tests
require actual Network::step parity across inertial flow against an adverse
pressure gradient, closure, reopening, signed quadratic loss, history
derivatives, chronological inverse, rollback, checkpoint and exchange.
An added native 0D–1D fixed-grid full-field versus native replay case
exercises R/L/K and a unilateral valve, including held/ramp and multirate
paths. Existing numerical tolerances are not relaxed. Full native build,
execution and integration acceptance remain pending CI.
