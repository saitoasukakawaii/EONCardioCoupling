# COUPLE-VAL-10a2/a3: native full-field periodic and exact whole-beat restart

This test is stacked on the full-field periodic driver (VAL-10a1, PR #75).
Use the pinned native state overlay and the existing synthetic ideal-valve
four-chamber, systemic artery, systemic vein and resistive-compliant bed
fixture. Four FV cells per vessel; no dynamic valve or viscoelastic history.

## Numerical protocol

The reduced native solver prepares the new coarse-grid fixture to its own
sampled periodic orbit (at most 100 beats). This preparation is not counted
as full-field convergence. Starting from that accepted state, continue
independently with the simultaneous full-field solver, at most 20 beats.
Use 0.8 s heart period, 40 indexed phase bins per beat, nominal macro step
at most 0.0005 s, and a native CFL cap of 0.4 times the accepted native
maximum step. Retain the established full-field nonlinear and linear
tolerances. The optional step limiter and retry do not prove a fixed
single-substep schedule across all windows.

Compare every complete beat to its predecessor, with two consecutive
passing comparisons. The fixed absolute tolerances are 1 Pa for junction
pressure, 1e-9 m3/s for phase-mean flow, 0.01 mmHg for 0D nodal pressure,
0.005 mL for volume, 0.01 mL/s for branch flow, and 1e-9 in SI for
FV area and flow. Relative tolerance is 1e-3. Inventory and external
supply are additionally observed; no unsupported motion, pericardial
or viscoelastic history is silently omitted. These are the previous
native phase-periodic tolerances, not a new physiological target.

After convergence serialize the actual full-field checkpoint, restore
into fresh independent native instances, require byte-identical checkpoint
roundtrip and physical state, then run exactly one additional beat on both
systems. Require identical phase histories and final checkpoints, and
check that the direct next beat stays within the declared periodic limits.

## Independent audit

Archive all complete full-field beats with initial state, absolute phase
times, endpoint pressure/volume/flow/area, phase-mean signed port flows,
native inventory and external supply. The Python auditor recomputes every
phase comparison and streak, all chamber/bed pressure and branch laws,
domain bin-mass balance and junction balance, native inventory and net
systemic transport. Validate the direct and restored histories and
checkpoint bytes/clock, including the predecessor of the replayed beat.

Fixed independent limits include 2e-12 m3 for domain phase-bin mass,
1e-10 m3/s for junction bin-mean flow, 1e-9 m3 for total inventory drift,
2e-15 m3 for native FV inventory reconstruction, 1e-15 m3 for external
supply, 1e-8 mmHg for pressure laws and 1e-7 mL/s for ideal branch laws.
Seven injected faults must be rejected on actual evidence. The self-test
only qualifies the phase comparison arithmetic.

No ordinary native regression is explicitly rerun by the dedicated workflow.
Failures retain whatever history/checkpoint/log evidence was written.
Native compilation, actual convergence, checkpoint replay and independent
numerical acceptance remain pending CI. A sampled synthetic periodic orbit
is not a Floquet stability proof, long-run clinical qualification, or a
published physiological replication. No solver tolerance is relaxed.
