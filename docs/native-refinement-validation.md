# COUPLE-VAL-04: native 0D–1D time and space refinement

This synthetic arterial tube uses the actual pinned EONCardio1D nonlinear FV kernel coupled through the existing implicit pressure/volume interface to two distinct native passive BE RCR models. Reservoir pressures are 10400 and 9600 Pa; initial storage and junction pressures are 10000 Pa. Geometry, material, boundary data, solver tolerances and held-pressure quadrature are fixed across all levels. No physiological calibration or published waveform is implied.

## Experiment matrix

The common horizon is 1/64 s and snapshots are taken at 17 identical binary-exact times (including zero). Each macro-window has exactly one native FV step and one 0D BE step; no retries or adaptive grid changes. Require a margin dt < 0.65 times native maxDt.

| Series | Level | Native cells | Macro-windows |
|---|---|---:|---:|
| Time | t0 | 16 | 128 |
| Time | t1 | 16 | 256 |
| Time | t2 | 16 | 512 |
| Time and space | t3 | 16 | 1024 |
| Space | s0 | 8 | 1024 |
| Space | s2 | 32 | 1024 |
| Space | s3 | 64 | 1024 |

There are seven unique runs and 4992 accepted windows. The finest time run is reused in the spatial series. The spatial series holds dt fixed; it estimates spatial self-convergence at that time step, not the zero-dt spatial truncation error.

## Predeclared gates and receipts

The independent Python auditor replays the closed-form BE RCR recurrence from accepted pressure commands and reconstructs every port, reservoir, domain and global volume ledger. It checks pressure work against held pressure times actual inward volume, verifies the sampled FV inventory by integrating cell areas, and rejects incomplete, nonfinite, zero-flow or inconsistent evidence. The CSVs contain every accepted window and raw area/flow cell snapshots, not precomputed error metrics.

All four levels in each series are conservatively averaged onto eight common control volumes before comparing synchronized snapshots. The primary dimensionless error is the Euclidean combination of RMS area and RMS flow differences scaled by pi*(0.003 m)^2 and 1e-5 m3/s. Interface pressure RMS (scaled by 400 Pa) is reported separately. Each series must have strictly positive finest-neighbor error and successive errors to the finest reference must decrease by a factor of at least 1.05. Adjacent-grid log2 ratios are reported as observed orders, not required to equal a formal order. The finest result is a numerical reference, not an exact PDE solution. These are deliberately empirical gates for a bounded transient; separate manufactured/analytical verification is still necessary.

The independently declared volume balance thresholds are 1e-15 m3 at each junction, 2e-15 m3 for each storage/native domain, 2e-13 m3 globally, and 2e-12 J for pressure work. The independent RCR pressure threshold is 1e-6 mmHg. Both raw CSVs are SHA-256 bound in the audit JSON. The auditor also includes arithmetic tests for projection, a known first-order sequence, and rejecting a nonconvergent sequence.

```sh
cmake --build build-native --target test_native_refinement --parallel 2
ctest --test-dir build-native -R '^coupling_native_refinement$' --output-on-failure -V
python3 tools/verify_native_refinement.py --self-test
python3 tools/verify_native_refinement.py build-native/native_refinement_ledger.csv build-native/native_refinement_fields.csv build-native/native_refinement_audit.json
```

A separate targeted workflow builds and runs only this new native test and uploads raw evidence even when acceptance fails. Existing repository-wide CI is unchanged. Qualification remains pending until native execution and the independent audit pass. No production solver or tolerance is changed.
