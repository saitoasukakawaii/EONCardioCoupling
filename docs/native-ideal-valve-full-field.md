# COUPLE-VAL-08a: ideal diode native expanded BE qualification

This extends only the passive native expanded BE model to positive-resistance,
zero-inertance ideal diodes, not active elastance, inertial diodes, dynamic
leaflets, quadratic losses, RK4 or clinical heart models. The eliminated
linear tangent and one-step nodal-only residual stay linear-only.

For a diode, native eliminated q=max(dp/R,0) is represented as
R*q-max(dp,0)=0 in the expanded p/v/q unknown vector. The generalized
directional action selects open iff dp>0 at each Newton candidate; at a
tie it selects the closed branch, as upstream BE does. The mask is frozen
for its A action and chronological block inverse, recomputed for each
candidate, never inferred from the direction vector. Exchange remains
the integral of solved flow. Acceptance independently reconstructs the
native eliminated branch law and canonicalizes algebraically closed
diode history to exact zero, so native restart cannot contain negative
closed-valve roundoff. No native solver convergence tolerance changed.

Existing CI runs the augmented test_cardio0d_tangent and
test_native_full_field_1d. The first exercises imposed-pressure
open-to-closed and closed-to-open transitions on multistep grids, native
Network::step parity, off-kink finite differences, chronological inverse,
transactional rejection, and unsupported inertial-diode preflight.
The second compares native reduced and full-field Newton under opposite
drives, with held/ramp pressure, multiple 0D BE steps and matched
single-FV-step 1D windows; checks valve law, state and port exchange,
raw accepted FV fields, closed inventory and synchronized clocks.

Acceptance limits are fixed in the test sources. Numerical qualification
is pending actual CI. The two coupled cases exercise both active-set
regimes, not a complete switching heartbeat; this is not dynamic valve
or physiological validation. No existing validation result is replaced.
