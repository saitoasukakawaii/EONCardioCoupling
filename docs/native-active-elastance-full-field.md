# COUPLE-VAL-08b: active native BE full-field elastance

Stacked on VAL-08a, still requiring its acceptance. Support independent native
atrium, ventricle and cosine activation laws with fixed physical time and
constant nonnegative viscosity. Time-only elastance matches pinned native
Network::elastance (Liang atrium/ventricle and cosine timing); precompute it
for each actual BE right endpoint. For a storage node the expanded equations
are

    p_k - p_ext - E(t_k)*(V_k-V0) - s*(V_k-V_(k-1))/dt = 0
    V_k - V_(k-1) + dt*sum(q_out) = 0

A uses E(t_k), not E(t_start); chronological local inverse retains the
previous-volume viscosity term for every supported storage activation.
The accepted eliminated nodal balance uses the same right-end E and native
BE storage denominator dt*E+s. Active or valve models do not enter the
legacy passive-only nodal residual or reduced analytic tangent; they retain
the existing native FD fallback for reduced coupling.

Existing CTest targets now include two 205-window (0.82 s at HR 75) native
0D phase-wrap oracles, without and with ideal valves. Each macro-window uses
two actual BE substeps. Native Network::step constructs the independent
trajectory at the identical pressure commands and right endpoints. All
three activation amplitudes must be exercised, and at least one valve must
both conduct and close in the valve case. Check every expanded residual,
native accepted p/v/q, signed exchange, accumulated inventory, smooth
directional action/chronological inverse, off-solution correction, failed
acceptance rollback and checkpoint replay beyond the period boundary.
An added native 1D/active 0D case reuses the fixed-grid full-field versus
original native replay test, with held/ramp windows, field/exchange/work
parity and restart/adaptive checks. Existing numerical tolerances unchanged.

Actual compilation and native numerical acceptance remain required. This
qualifies only the time-driven independent elastance scope; two-Hill,
Mynard/septal/pericardial, pressure-dependent viscosity, inertial/dynamic
valves, RK4, full biventricular coupled-beat and physiological/literature
validation are separate tasks. No pre-existing validation is superseded.
