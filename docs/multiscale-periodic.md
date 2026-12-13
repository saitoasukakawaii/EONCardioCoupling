# Mixed graph full-state periodic qualification

This optional CLI mode uses the existing transactional native coupling integrator and the same actual graph compiler and native domain adapters as the GUI. No surrogate solver is introduced. The test is a synthetic four-chamber, arterial/venous graph, not a reproduced clinical waveform or calibrated patient model.

```sh
python3 tools/multiscale_graph.py examples/multiscale/periodic_closed_loop.eon --out periodic-manifest.json
build/eon-multiscale periodic-manifest.json periodic-output
python3 tools/audit_multiscale_periodic.py periodic-output --expect converged
```

The graph settings.periodic object enables the periodic mode. The period is 60/hr; macro_dt_s is a maximum substep, and phases selects equally spaced phase endpoints. max_cycles limits the number of complete beats, consecutive specifies consecutive comparisons below tolerance. Tolerances are explicitly SI: pressure_abs_pa, flow_abs_m3_s, volume_abs_m3, area_abs_m2 plus relative. The metric is abs(a-b)/(abs_tol + relative*max(abs(a),abs(b))) over all interface pressures, phase-bin mean inward port flows, native 0D pressure/volume/branch flow, direct storage pressure/volume, and actual 1D area, flow, pressure and available area history. Unsupported cardiac mechanics fail closed.

The last two complete beats, channel metadata, completion receipt and independent audit are retained. The audit reconstructs phase alignment, all channel errors, port-flow sums and cumulative inventory from the receipts and raw phase data. A one-beat run finishes without a convergence claim. The native numerical qualification is separate from the current short-transient browser workflow; GUI periodic controls and plots require follow-up wiring. Current model limits (in particular unsupported complex cardiac mechanics) are unchanged. No literature or clinical accuracy assertion.
