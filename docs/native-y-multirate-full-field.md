# COUPLE-VAL: native full-field multirate Y/RCR

This extends the single-substep Y/RCR qualification without changing its fixture or thresholds. All four domains (three native linear BE RCR models and one actual nonlinear native bifurcation) now participate in simultaneous full-field Newton. The new test runs six held and six linear-pressure macro-windows after eight short reduced-solver warm-up windows. The 0D maximum substep is 0.30 times the initial native CFL step, each macro-window is 1.20 times the accepted native CFL step, and the fixed native grid targets 0.65 times 0.8 times that CFL step. Both domains must use multiple substeps and their counts must differ in at least one window per mode.

## Independent validation

- Reconstruct every intermediate 0D pressure, compliant storage volume and proximal/distal branch flow from the closed-form BE RCR recurrence, using the actual right-endpoint pressure on its own grid.
- Clone the accepted native predecessor and use the ORIGINAL native explicit trialStep/commit API on the fixed FV grid; do not call the full-field residual, tangent, candidate acceptance or coupling solve in the oracle.
- Compare each intermediate FV cell area and flow against the explicit replay; ensure final committed cells equal the actual solved fields. Recompute native pressure work by summing each substep pressure command times its signed integrated inward volume.
- Check interface volume balance, every storage domain ledger, global inventory corrected for external reservoirs, synchronized clocks, and nontrivial exchange. Restore a checkpoint into a distinct earlier full-field state and require exact next-window replay.
- Export 36 window/port rows with pressure endpoints, independent grid counts, RCR storage pressure and volume changes, actual integrated volumes, actual and independently replayed native volume/work, native inventory and maximum cell differences. The independent Python audit rederives grid counts, BE recurrence, domain and global ledgers; it checks the C++ replay receipts, not the underlying FV equations independently of the native kernel.

The C++ comparisons use predeclared absolute-plus-relative tolerances, and the Python audit additionally applies absolute limits for the window evidence (including 1e-15 m3 junction, 2e-15 m3 local volume, 2e-13 m3 global and 2e-12 J pressure work). No solver tolerance is relaxed. Full native CI and the independent evidence audit must pass before qualification; source-level implementation alone is not a result.

```sh
cmake --build build-native --target test_native_y_rcr --parallel 2
ctest --test-dir build-native -R '^coupling_native_y_multirate$' --output-on-failure -V
python3 tools/verify_native_y_multirate.py build-native/native_y_multirate.csv build-native/native_y_multirate_audit.json
```

This is a bounded synthetic arterial bifurcation with passive RCR circuits, prescribed remote reservoirs and fixed per-window grids. It does not qualify general nonlinear 0D valves in full-field mode, adaptive native CFL scheduling, long-time physiological stability, discretization convergence, clinical accuracy or literature waveform reproduction. Preserve the raw CSV and audit JSON with the pinned revision and CI run. The test is separate from the original single-substep qualification.
