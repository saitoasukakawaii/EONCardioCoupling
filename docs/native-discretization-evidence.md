# COUPLE-VAL-09g1/g2: actual mesh and accepted integration grid

This qualification layer records the accepted macro windows and the actual
native integration substep counts. It does not change the time integration,
solver tolerances or equations.

For each accepted window in a provisional periodic beat, the native
eon-multiscale runner writes one row per native 0D/1D domain to
periodic_windows.csv:

    beat,phase,nominal_window,t0_s,t1_s,rejected_steps,domain,dimension,native_substeps

Indices for beat, phase and nominal window are one-based; domain indices
are zero-based. The callback sees the accepted trial coupler, not rejected
Newton iterates. A later failure can roll back the entire beat, so a
partial output directory or a run without a successful complete.json
cannot be qualified. Direct storage domains are not native integration
backends and have no rows. The 0D diagnostic is set only after successful
ordinary or full-field state acceptance, and is cleared on restart;
the checkpoint format is unchanged. Existing 1D accepted native substep
counts are used without changing the native solver.

## Strict independent audit

```sh
python3 tools/verify_native_discretization.py --self-test
python3 tools/verify_native_discretization.py effective.json native-output discretization.json
```

The new receipt must not replace original evidence or an existing receipt.
The verifier requires a successful completed periodic run, a matching
period, phase count and actual number of accepted windows, and exactly
one native substep per macro window in every native 0D and 1D domain
throughout all completed beats. It independently reconstructs the indexed
macro schedule and checks the exact inter-window continuity, per-domain
clocks and zero rejected steps. Small endpoint roundoff is accounted for;
no physical step change is allowed. A retry or hidden CFL subcycling
invalidates this strict refinement gate, not necessarily the solution
itself. A future multirate gate must instead record and compare actual
internal substep endpoints.

The mesh is reconstructed from native periodic_labels.csv and the channel
kinds. Each configured vessel must contain exactly the expected cells at
physical uniform cell centres, with instantaneous area, flow and static
pressure channels sharing coordinates. This first strict gate is restricted
to elastic uniform meshes, not arbitrary meshes or viscoelastic total
pressure. It emits a canonical actual-mesh digest that deliberately
excludes time-grid metadata and raw label order, so a time sweep can
require identical actual mesh bytes. Keep the original labels, channels,
window trace, effective config and both native completion receipts.
The independent report binds their SHA-256 hashes.

The legacy pinned 2515d1f1 1D overlay does not expose the positionM and
staticPressurePa fields already used by the GUI/multiscale application.
The existing Native graph periodic qualification workflow pins Cardio1D
at df4f7c765270efc3cefe40e0a614ce08832d5869, which exposes both fields,
and Cardio0D at 01d285332ca03dda19558f3aeb7b230e3ce13f57. It now audits
periodic_windows.csv from its existing converged and intentionally
unconverged cases with --trace-only, reconciling actual macro/substep
counts, retry totals and clocks. This is not a strict single-substep pass;
the existing periodic fixture intentionally uses 0D subcycling. The
workflow also preserves original execution logs and trace receipts.
This change still requires actual passing CI results. This PR neither reconstructs fake geometry
from the configuration nor substitutes elastic-only pressure for
viscoelastic total pressure. Existing adapter/core tests qualify only
the code paths they compile and execute.

The manufactured regression does not execute a native solver. Old
archives lacking periodic_windows.csv cannot be upgraded to this strict
gate merely by inventing a trace. The next stage binds the five independent
grid receipts and waveform exports to the preregistered batch plan and
constructs the schema-2 literature refinement manifest.
