# VAL-10c3b / VAL-10c4a — retained periodic seed, whole-beat comparison and restart

Run 49313231296 expired at 150 minutes with only one stable comparison.
Its partial evidence cannot seed a continuation. The replacement changes
only the execution budget and log filtering. The optional junction overlay
is excluded from the source diff because this target applies only the
hash-checked state overlay.

This is a stacked follow-up to VAL-10c3a (#87). It must not interrupt
the original run 49450674242 or repeat its reduced preparation or
full-field convergence. The exact registered source head is
b5368531d3f5cb5c5e1304f4eae9d7e8bdaa5e02. If its solver, graph or
qualification must be changed, explicitly re-register the accepted
source instead of substituting a different artifact automatically.

The readiness check requires the original workflow to succeed and
the exact #87 head to merge. While waiting, the separate job only
compiles the new target and runs small refusal controls. A skipped
continuation job is not numerical acceptance. Retarget the stacked
PR to main after #87 merges, verify the new source matches the
recorded numerical kernel/overlay, and run the affected gates.
The downloaded archive digest is checked against its exact Actions
artifact metadata, and the original independent receipt and each
bound raw member are checked again. The original manifest, including
its numerical policy, is reused rather than recompiled by a newer
GUI graph compiler. The actual original upstream pins and overlay
digest must match. No previously accepted native trajectory is rerun.

## New numerical protocol

Restore the archived converged full-field checkpoint byte-for-byte
into fresh native instances. Clone its physical states into a reduced
Coupler with identical time and junction pressures. Advance both on
one common grid for 0.8 s in 40 phase bins. Use held pressure and the
same nonlinear tolerances as VAL-10c3a, a common maximum step of
0.00015 s and 0.4 times the smaller native CFL. Require exactly one
actual native BE/FV update per domain per accepted window, without
retry, fallback or reseeding. A failed step is evidence of failure,
not an instruction to loosen the thresholds.

At phase 20, serialize the uninterrupted full-field trajectory, and
restore a second full-field instance from that checkpoint using a
fresh native construction. Continue the two full-field instances on
exactly the same grid for the remaining 20 phases. Require exact
step pressure/volume/field reports, physical endpoint states and
native work for the restarted trajectory. Archive both checkpoints,
direct/replay sampled histories and exact final checkpoint bytes.
This repeats only a new half-beat for the actual restart check.

## Independent acceptance

The independent auditor reuses the independent VAL-10c3a state
layout, physical-law and convergence definitions, not a production
solver. Check every accepted window, actual native substep counts,
domain inventory and signed port exchanges, held-pressure native 1D
work, phase integral linkage, paired phase error and periodic drift
against the previously qualified orbit. Require both complete phase
histories to meet the existing periodic scaled error threshold of
one (not the stricter short-probe absolute difference claims).
Retain the existing phase and transport tolerances. New per-window
limits are 2e-15 m3 domain balance, 1e-15 m3 junction balance and
2e-12 J native held-pressure work reconstruction, as in VAL-10c2.
Require exact replay phase and checkpoint bytes. Six corruptions
of actual accepted evidence must be rejected.

Only the C++ driver tests exact equality of every replay step;
the independent archive checks sampled replay and checkpoint
identity. The per-window work check covers native interface pressure
work, not all volume/energy changes or discrete dissipation.
VAL-10c4b1 now records every accepted native 0D/FV endpoint and audits
lumped BE energy and coupled pressure work on the very same trajectory
(see val10c4b1-complex-be-energy.md). Complete FV discrete energy,
internal junction energy, and later common-version production or
clinical qualification remain separate tasks.

The new native compile, controls and numerical continuation must
pass before merge. There is no new acceptance claim at upload.
