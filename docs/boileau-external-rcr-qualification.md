# VAL-09h1–h5 — Boileau external native 0D–1D RCR qualification

## Source registration (before simulation)

Boileau et al. 2015, paper DOI 10.1002/cnm.2732; original author dataset
DOI 10.6084/m9.figshare.1586944.v1 (CC0). The original data are fetched with
the pinned Cardio1D author-data tool, checked against publisher size/MD5
and SHA-256, and checked for text-member equivalence against the previously
uploaded Wiley supplementary ZIP by the pinned archive assembler. Preserve
the original source receipt, derived archive provenance, case mapping and
actual raw output. Do not commit generated copies of large source archives.

Prior Cardio1D native loaded-network evidence:
https://github.com/saitoasukakawaii/EONCardio1D/actions/runs/49219264621
B2–B6 jobs completed successfully; B1 failed, including a DG spatial
reference reader error. This is historical evidence, not proof of the
current external Coupler path; no automatic rerun of those trajectories.
The old B1 failure is not a newly diagnosed physical-model failure.

| Target | Source model | New external-Coupler scope |
|---|---|---|
| B2 CCA | one arterial vessel, prescribed inlet, one RCR | primary |
| B3 UTA | one arterial vessel, prescribed inlet, one RCR | second independent target |
| B4 aortic bifurcation | parent + two iliac vessels, prescribed inlet, two RCRs | multibranch target |
| B5 silicone network | original resistive terminal/experimental data | not supported by this positive-C RCR driver |
| B6 ADAN benchmark | larger arterial tree/terminal loads | separate scalability qualification |
| B1 single pulse | absorbing outlet, not RCR | retained historical failure, not a target here |

The initial new case-specific gates are registered automatically before
execution from the actual reference data: the same author geometry, initial
conditions, constitutive settings, original prescribed inlet and terminal
loads as the pinned mapping. Do not confuse B2/3/4 with an original
closed-loop cardiac model. The test-only mixed-boundary bridge uses the
native flow-controlled inlet; terminal pressures are determined by the
production Coupler and native Cardio0D backward-Euler RCR adapters. The
native embedded loaded-network solver is not called. No production
discretization or solver tolerances are changed.

## Fixed-grid campaign

For each case independently, five resolutions are computed: spatial
coarse/medium/fine (cell counts in ratio 1:2:4, identical finest time step)
and temporal coarse/medium/fine (8,000/16,000/32,000 windows per beat,
identical fine mesh). Use the original fixed cycle budgets (12/24/32),
1,000 output samples per beat and exact common physical observation sites.
Reject any native CFL violation; no retries/subcycling may change the
registered time grid. These are predeclared engineering choices, not
discretizations prescribed by Boileau.

The independent audit reconstructs actual cell-centre coordinates,
accepted macro clock, imposed and native inlet volume, native volume
change, junction balance and the SI backward-Euler RCR recurrence.
The original mapped author-point error/periodicity and mass checks
are additionally applied to each trajectory. The final schema-2 suite
uses full author FVM beats bracketed by actual multibeat data (interpolate
only inside the source support), pressure and axial flow at fixed
locations, and signed transported volume. No fitted phase or amplitude.
The additional SI acceptance gates use 1% of the maximum absolute
reference pressure, 2% of the maximum absolute reference flow, that
flow tolerance times the period for integrated-flow error, and
apparent refinement order >= 0.5 with a fixed declared roundoff floor.
These are project qualification thresholds, not paper-derived tolerances.
Failed checks remain failed. A reference coverage or source-equivalence
failure stops registration rather than inventing a full beat.

The workflow pins native Cardio0D at 01d285332ca03dda19558f3aeb7b230e3ce13f57
and Cardio1D at bdcadfe75d8cf5201c5008143ec2ad5d664f0e71 (the earlier
published-network native evidence revision). A separate build/test is
required for this external-coupling combination.

## Failure handling

The three case jobs are independent (fail-fast disabled). Each retains
the new source mapping, exact configurations, actual mesh, per-window
ledger, waveforms, execution logs and per-level status. A numerical
failure does not become a successful receipt by moving a limit; a timeout
or missing grid blocks the five-level suite. Keep original failed archives.
A subsequent run should reuse completed evidence if it remains relevant,
not automatically launch the same solve. The current runner only creates
a new archive; cross-run resume is deliberately not implemented here.

Mynard & Smolich 2015 (10.1007/s10439-015-1313-8; 2016 erratum
10.1007/s10439-016-1564-z) is a separate VAL-10 full-circulation target.
The original complete topology, organ beds, cardiac interactions,
wall laws, and independent waveforms must be mapped; the synthetic
multiterritory periodic test cannot establish that reproduction.
