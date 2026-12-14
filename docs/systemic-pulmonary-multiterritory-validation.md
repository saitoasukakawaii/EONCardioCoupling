# VAL-10 — synthetic full systemic-pulmonary multiterritory qualification

This is an engineering verification circuit, not a calibrated patient or
reproduction of Mynard and Smolich (2015). It extends the native one-beat
two-territory systemic test and the already qualified simple periodic
graph to a different topology. Existing accepted calculations are not
rerun by this dedicated job.

The registered graph contains four time-varying elastance chambers,
four ideal valves, two systemic regional compliance/resistance beds,
an arterial bifurcation, two distinct systemic venous paths merging at
the heart return, and explicit 1D pulmonary artery and vein coupled
through a compliant pulmonary microvascular bed. All seven 1D vessels
use the native solver; all lumped storage and branches use the native
0D solver. The closed-loop graph contains no independent pressure or
flow supply. Junction pressures are initial guesses, not applied
physiological pressure boundary conditions.

## Registered acceptance

- 40 phase bins per cardiac cycle (0.8 s), a 100-beat budget and two
  consecutive stable beats, with the existing periodic absolute
  and relative tolerances; no tolerance adaptation.
- Preserve the original graph, compiled native manifest, exact three
  source revisions, executable digest, solver logs, last two periodic
  field histories, channel and physical label maps.
- Reuse the existing independent periodic auditor for full sampled
  state convergence, history consistency and junction volume balance.
- Independently reconstruct each native domain's volume from original
  lumped node volumes and current 1D cell areas, using the verified
  uniform mesh coordinates. Phase-bin volume increments must match
  native inward port flux integral to 1e-11 m3; closed-loop inventory
  drift must be <= 1e-9 m3.
- The reported other external volume must remain zero.
- Integrate actual phase-mean port flow over each bin. Require positive
  systemic and pulmonary net transport, positive regional transport
  and nonzero LV/RV volume excursions. Require combined regional inlet,
  combined regional venous return, pulmonary inlet/distal/return, and
  sampled ventricular volume excursions to agree with systemic outflow
  within 0.2 mL + 0.5% of systemic stroke volume. These are numerical
  engineering thresholds, not clinical norms.
- A nonconverged or failed calculation remains failed. Retain original
  evidence; do not fit parameters to the test or silently relax limits.

The first run has not yet completed. This test cannot establish clinical
accuracy, full-field monolithic equivalence, independent spatial/time
refinement, or reproduction of the original whole-body Mynard model.
Those require separate original-data and numerical qualification gates.
