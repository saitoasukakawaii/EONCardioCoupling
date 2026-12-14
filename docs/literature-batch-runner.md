# COUPLE-VAL-09f: registered five-level native periodic batch

This tool orchestrates the existing eon-multiscale executable; it does not
implement a numerical kernel, download a paper, or decide acceptance limits.
A complete batch is execution evidence only.

## Register before running

Provide a JSON specification with these fields:

```json
{
  "schema": 1,
  "case_id": "actual-registered-paper-case",
  "reference_doi": "actual-reference-doi",
  "source_revisions": {
    "coupling": "<40-digit Git commit>",
    "cardio0d": "<40-digit Git commit>",
    "cardio1d": "<40-digit Git commit>"
  },
  "executable_sha256": "<64-digit SHA-256>",
  "space_ratio": 2,
  "time_ratio": 2,
  "inputs": {
    "fine_configuration": {"file": "fine.json", "sha256": "<actual SHA-256>"},
    "reference": {"file": "original-reference.csv", "sha256": "<actual SHA-256>"},
    "protocol": {"file": "protocol.json", "sha256": "<actual SHA-256>"}
  }
}
```

All placeholders must be replaced. The fine configuration is the actual
self-contained native version-1 JSON graph manifest, containing 0D and 1D
domains, explicit 1D vessel labels, lengths and M cell counts, and periodic
settings. No arbitrary external include or configuration file is staged.
The caller must register a physically faithful case and a nonempty protocol
JSON object with reference sites, units, orientations, phase convention,
comparison metrics and limits, and source/build/overlay provenance before
running. This tool freezes protocol bytes, not their scientific adequacy.
Do not register example tolerances as paper-derived values.

The executable digest is obtained from the actual built native binary;
record the build environment and dependency versions separately.

## Nominal resolution plan

The fine vessel cell counts must be divisible by space_ratio squared,
leaving at least two cells at the coarsest level. Only M is changed in
the spatial sweep, across every 1D vessel. The time sweep retains the fine
mesh and multiplies both macro_dt_s and max_0d_dt_s by time_ratio or its
square. The actual periodic driver uses ceil(phase_duration/macro_dt_s)
nominal windows per phase. The planner verifies that the resulting counts
are exactly related by the requested integer time ratios, rejecting
ambiguous floating-point count changes. The phase grid, physical parameters,
topology and other controls are invariant. The nominal step is
phase_duration divided by the window count, not the requested cap.

CFL subcycling, retries, actual accepted time grids and mesh coordinates
still require independent verification; these nominal controls alone do not
demonstrate independent spatial and temporal discretization convergence.
If the actual native discretization violates the intended sweep, retain the
results as failed qualification evidence instead of relaxing thresholds.

## Prepare and execute

```sh
python3 tools/run_literature_batch.py prepare specification.json evidence
python3 tools/run_literature_batch.py run evidence --executable build/eon-multiscale --timeout 1800
```

The timeout is seconds per run and is an example, not a runtime estimate.
Prepare creates a new archive with original input bytes, a deterministic
plan and five exact effective manifests. Run verifies the registered input
and generated configuration hashes, checks the executable hash before each
run, invokes the native executable directly without a shell, and captures
combined stdout/stderr. Each run has an isolated output directory and an
atomic receipt binding the plan, configuration, executable, log and native
output hashes. The native status must indicate completed and converged
periodic execution and all required original files must exist. This status
does not independently establish convergence.

A subsequent invocation reuses a completed run only when its receipt and
all archived output/log hashes agree with the same plan. It never silently
recalculates completed runs or overwrites failed or incomplete directories.
On failure, inspect and retain the archive; use a new preregistered archive
for a changed calculation. Use one writer per archive. The batch receipt
binds five individual completion receipts; it does not establish literature
accuracy or prove the executable's source identity.

Next, independently extract physical-site waveforms, verify actual mesh and
accepted integration grids, and assemble the schema-2 refinement suite from
those verified results. Do not substitute the declared mesh plan for actual
native mesh evidence. Retain original reference data subject to its licence.
The manufactured self-test uses an injected fake execution function only;
it is not a native simulation or a published validation case.
