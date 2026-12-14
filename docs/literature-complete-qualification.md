# COUPLE-VAL-09g3/g4 — complete offline batch qualification

This stage connects the registered five-run batch, independent native
periodic conservation audit, strict actual-grid audit, fixed-site waveform
extractor and schema-2 refinement verifier. It never runs the solver.
Existing original evidence is immutable. The qualification bundle is a
new self-contained copy; budget disk space for the raw outputs.

## Register the protocol before computing

The batch specification and fine configuration remain as documented in
literature-batch-runner.md. For this complete gate, protocol.json must have
the following structure (illustrative placeholders, not a real reference
or preapproved tolerance):

```json
{
  "schema": 1,
  "period_s": 1.0,
  "source_build": "actual source commits, overlays, build options and runtime provenance",
  "reference": {
    "source": "actual published reference file, site and convention",
    "time_column": "t",
    "time_unit": "s",
    "phase_origin_s": 0
  },
  "observations": [
    {
      "name": "P_mid",
      "kind": "pressure",
      "domain": 1,
      "object": "artery",
      "site": "published physical observation location",
      "x_m": 0.05,
      "reference": {"column": "P", "unit": "mmHg"},
      "simulation_sign": 1,
      "reference_limits": {"rmse_si": 100.0},
      "refinement_limits": {
        "space": {"min_order": 0.8, "max_fine_medium_rmse_si": 50.0, "roundoff_rmse_si": 1e-9},
        "time": {"min_order": 0.8, "max_fine_medium_rmse_si": 50.0, "roundoff_rmse_si": 1e-9}
      }
    }
  ]
}
```

Include at least one pressure and one flow observation. Every flow
observation must also specify an integral_error_si_s limit (m3).
Native observations are instantaneous SI variables; explicitly declare
orientation with simulation_sign and optional reference.sign (both +1 or
-1 for flow, +1 otherwise). Omit x_m for unique native lumped observations.
For 1D, x_m must be inside the coarsest cell-centre support; no boundary
extrapolation. Register source and build provenance, meaningful physical
sites and tolerances before computing or examining results. The gate checks
structure, not whether the declared source or model is scientifically valid.
The illustrative snippet lacks the mandatory flow channel and is not
a runnable protocol.

## Commands

```sh
python3 tools/run_literature_batch.py prepare specification.json evidence
python3 tools/qualify_literature_batch.py preflight evidence
python3 tools/run_literature_batch.py run evidence --executable build/eon-multiscale --timeout 1800
python3 tools/qualify_literature_batch.py assemble evidence qualification
```

Preflight checks registered inputs, reference coverage, units, signs,
limits and coarsest-grid coordinate support before native computation.
Assembly requires five completed run receipts and checks their exact
binding to the registered plan, executable, configurations, logs and raw
native outputs. It re-runs only independent postprocessing, not numerical
simulation. It copies the bound bytes to a staging directory, rechecks the
copied inputs, recomputes the independent periodic history/last-beat mass
audit, the actual native grid audit and waveform extraction. The strict
gate requires one native update per macro window, no retries, uniform
elastic cell-centred meshes, and matching actual resolution and time-grid
counts. Time sweep mesh hashes must be identical; spatial sweep time steps
must be identical. The resulting suite.json is schema 2 and points to the
actual reconstructed mesh, exact effective configurations and raw logs.
Comparison reads the original preregistered limits without modification.

The new bundle contains the original batch snapshot plus all individual
periodic, grid and waveform receipts, suite.json, literature_audit.json
and qualification.json. A numerical reference/convergence failure also
publishes a complete bundle with status fail and exit code 1. Malformed,
incomplete or corrupted archives raise an error and leave the original
archive intact; no new qualifying bundle is published. Use one writer and
a new destination. The scope is archived numerical qualification, not
authenticated executable identity, true clinical accuracy, or proof of
scientific equivalence to the paper. A manufactured end-to-end test is
explicitly not a native or literature reproduction.

The full integration depends on PR #69 (batch execution) and PR #70 (native
grid evidence); they must be separately reviewed and merged before this
integration is merged. The existing native source/GUI runtime requirements
remain unchanged.
