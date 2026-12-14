# COUPLE-VAL-09 — independent archived literature refinement gate

This postprocessor is independent of the active-valve and energy PR stack.
It neither runs nor modifies the native solver. It extends the single-waveform
comparison protocol in literature-validation.md with separate space and time
refinement sweeps on the same published case.

Five native trajectories are required, with a shared finest trajectory:

| runs key | relative mesh scale (example) | time step (example, s) |
|---|---:|---:|
| space_coarse | 4 | 0.001 |
| space_medium | 2 | 0.001 |
| fine | 1 | 0.001 |
| time_coarse | 1 | 0.004 |
| time_medium | 1 | 0.002 |

The table is illustrative, not a prescribed CFL or benchmark configuration.
Use an equal refinement ratio within each sweep and keep the other axis fixed.
Mesh scale means a representative cell length proportional to the mesh spacing
on every refined segment, not cell count. Record the actual mesh and integrator
step sizes separately, including any native subcycling; the script checks the
declared resolution metadata, not the physical discretization or the runtime.

For each declared observation channel, compute the exact piecewise-linear
phase-aligned SI RMSE D_cm and D_mf between consecutive grids over the declared
period. The apparent order is log(D_cm/D_mf)/log(r). Require both the order and
fine-medium RMSE limit for space and time. If both differences are below the
predeclared roundoff floor, report an undefined order and accept the absolute
difference only. A single below-floor difference cannot establish an order.
The finest solution must independently satisfy the original reference error
limits. At least one pressure and one flow channel are mandatory. Every
channel must specify an absolute SI RMSE limit; flow channels must also
specify integral_error_si_s (signed net transported volume in m3). Bias-only
acceptance is insufficient. Optional peak_phase_error_s uses shortest
circular distance on the declared period; flat or multiple equal peaks can
make it ambiguous, so only enable it for a meaningful unique peak. It is
never used to shift or fit a waveform.

The suite JSON schema (see self_test() for a complete runnable manufactured
example) has schema=1, case_id, reference_doi, period_s, solver_revision (full
commit SHA), invariant_configuration (file and sha256), reference (file,
sha256, source, time_column, time_unit, phase_origin_s), runs (five named
waveform records with mesh_scale and dt_s) and channels. Each channel has
name, kind, site, reference and simulation column/unit/sign mappings,
reference_limits and refinement_limits.space/time. Each refinement limit
contains min_order, max_fine_medium_rmse_si and roundoff_rmse_si.

All raw waveform bytes, the configuration and the manifest are hashed. Parse
the same bytes that were hashed. Preserve the original published data, exact
site and phase convention, actual native run configurations and logs, and
register tolerances before running or examining benchmark results.

### Strict portable archive and receipt publication

Keep the manifest and all referenced evidence files within the same archive
directory (subdirectories are allowed). File references must be relative,
without parent traversal; resolved symlinks must remain inside the archive.
Absolute-path manifests must be migrated to relative paths without changing
the original file bytes. Hashes are canonical lowercase 64-digit SHA-256.
The JSON reader rejects duplicate keys at any nesting level, non-JSON numeric
constants, and a non-integer schema tag. The manifest, invariant configuration,
reference and five trajectories must resolve to eight distinct paths.

An output receipt cannot replace any resolved input path. Receipt publication
serializes the complete finite JSON to a temporary file in the output
directory, flushes it and replaces the destination atomically. A failed
validation or publication can leave an older receipt in place: consumers
must check the current process exit status and manifest SHA-256, not just
the existence of a receipt. This is an integrity check for a supplied archive,
not authentication of a remote data source or proof of native execution. No fitted
phase shifts, pressure offsets or amplitude scaling are performed.

    python3 tools/verify_literature_refinement.py --self-test
    python3 tools/verify_literature_refinement.py suite.json audit.json

Exit 0 is an archived waveform gate pass, exit 1 a numerical gate fail;
invalid evidence raises an error. Neither a manufactured pass nor a user-
declared metadata field proves native execution, physical validation,
periodic convergence, or clinical accuracy.

The manufactured self-test covers apparent order 2 on both axes, wrong fixed
step, missing flow, nonconvergent data, digest corruption, indeterminate order,
missing mandatory RMSE/volume limits, net-volume failure, and optional peak
phase. Additional fault cases cover duplicate root/nested JSON keys, boolean
schema, NaN, absolute/traversing/escaping paths, noncanonical digests, aliased
inputs, input/output collision and atomic receipt replacement. The dedicated
CI job runs the comparator tests and current verifier self-test. No original paper data or native literature reproduction is claimed.
