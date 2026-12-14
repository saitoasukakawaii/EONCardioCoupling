# COUPLE-VAL-07: raw multirate FV evidence

The existing #50 held/ramp fixed-grid full-field fixture is unchanged in topology,
physics, time grids, and nonlinear/linear solver tolerances. Its accepted native
explicit replay now exports each raw outward port volume/work/command and each
predecessor, replayed, and solved FV cell area/flow. The existing CI run is reused;
there is no additional native numerical run inside the audit.

The original summary CSV remains unchanged. Two required sidecars use the
summary filename plus .ports.csv and .cells.csv. The Python audit independently
reconstructs the midpoint/held commands, inward signed work, each FV substep
inventory from 4 cells per vessel and fixed lengths 0.055/0.085/0.115 m, continuity
between all substeps/windows, per-window and cumulative inventory, raw volume/work
sums, and solved/replayed cell errors. Existing acceptance tolerances are retained;
the additional raw command and receipt consistency thresholds are fixed in the
audit before execution. Both held and linear cases must pass. Missing, duplicate,
unordered, nonfinite and nonpositive samples fail closed. Nine targeted mutations
of copies of the actual evidence must be rejected, without rerunning the solver.
All three input digests are retained in the resulting report.

Run the existing coupling_native_multirate CTest and then:
    
    python3 tools/verify_native_y_multirate.py build-native/native_y_multirate.csv build-native/native_y_multirate_audit.json

The new audit requires both raw sidecars; archived pre-VAL-07 summary-only
evidence remains interpretable using its original pinned verifier. CI preserves
all three CSVs. This is independent postprocessing of native outputs, not an
independent implementation of the FV flux/limiter or a literature validation.
Do not mark VAL-07 qualified before actual native CI and the raw audit pass.
