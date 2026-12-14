# VAL-10a — independent review of retained native baselines

The three original Actions artifacts below were downloaded and their complete
ZIP byte SHA-256 digests independently checked against GitHub's artifact
metadata. A separate Python 3 standard-library reviewer was executed on
those exact bytes; it imports neither a production solver nor the previous
audit implementation or PASS receipt. The resulting JSON receipts are
committed verbatim under validation/receipts/. No native calculation was
launched in this review.

| Original run | Artifact ID | Scope |
|---|---:|---|
| [49270851106](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49270851106) | 16741718630 | simple four-chamber arterial/venous periodic graph, and a one-beat nonconvergence control |
| [49270851210](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49270851210) | 16741969656 | two-territory one-beat native closed loop |
| [49270851169](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49270851169) | 16743127761 | synthetic short-time native spatial and temporal field refinement |

All three refer to PR #70 head a31a345cfce6135bcccdbfac39b250f0f4947f4b.
The original artifacts are finite-retention evidence; preserve the original
ZIP bytes in the project's evidence store. A future missing artifact is not
a reason to invent replacement data or automatically repeat the computation.

## Reproduction

Download the original artifact ZIPs (not extracted folders, nor re-zipped
files), retaining GitHub's artifact IDs and digests. For example, authenticated
GitHub API download of each pinned artifact may be used. Then run:

    python3 validation/review_val10_archives.py periodic native-graph-periodic-16741718630.zip new-periodic.json
    python3 validation/review_val10_archives.py territory native-multiterritory-16741969656.zip new-territory.json
    python3 validation/review_val10_archives.py refinement native-refinement-16743127761.zip new-refinement.json

The reviewer refuses changed ZIP bytes and an existing receipt path. A
local fault-injection test flipping one ZIP byte failed at the digest
gate, as intended. The exact tested reviewer Git blob is
f75c438834d8363f40232aff6cf4aec622d7caa6 (SHA-256
6377ba7bbfe5db2733265e71b74029f88d55616ed5363d3d60333e27fc456f87).

## Independent findings

* Periodic graph: 29 beats, 23,200 accepted windows, zero retries. The
  independently reconstructed worst consecutive-beat scaled error is
  0.5531569749457933. Reconstructing 0D storage and finite-volume inventory
  from the actual phase fields gives maximum per-domain phase balance
  2.579082975491336e-19 m3 and final-beat maximum global inventory drift
  7.24247051220317e-17 m3. Systemic forward transport is about 30.32186 mL
  per beat. LV/RV sampled volume excursions are about 30.32182/30.32128 mL.
  The accepted trace reveals five 0D updates per window; the arterial
  domain has four or five updates and the venous domain two or three.
  Thus it is a multirate periodic baseline, NOT a strict single-substep
  space/time refinement pass. The one-beat negative control is not periodic.
* Two-territory one-beat graph: 2,000 accepted windows; the maximum domain
  residual is 2.2194248451532796e-19 m3 and global drift 1.1987372899868731e-14
  m3. Heart outflow is 10.821623 mL, venous return 13.460915 mL, and the
  independently reconstructed heart-domain storage increase is 2.639292 mL.
  Their transport/storage identity closes to 5.793705359219414e-19 m3.
  This demonstrates why first-beat unequal return/outflow cannot be
  classified as mass failure or treated as a periodic stroke-volume mismatch.
* Native refinement: reconstruct the original seven grid trajectories,
  independently check the native mass exchange and SI-to-native RCR BE
  pressure recurrence, project physical A/Q cell fields onto a common eight
  cell grid, and compute adjacent normalized field differences. Observed
  spatial orders 1.32786336 and 1.42283011, temporal orders 1.00140099 and
  1.00027597. They are empirical orders on this finite-reference synthetic
  transient, not a general proof of solver order.

## Pending gates (no success promotion)

At review, PR #74's new Boileau external-Coupler author-data workflow
[49273332580](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273332580)
and PR #76's new systemic-pulmonary circuit
[49273847436](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273847436)
had not delivered native validation results. The above receipts cannot
substitute for those new trajectories. PR #72's original full CI cardio1d
job 151591473839 failed at Ubuntu package index refresh due to a Microsoft
repository HTTP 403, before configuration/build/solve. A targeted job
rerun was refused by GitHub while the workflow was still active; retry
only that infrastructure-failed job once eligible, not the already
successful numerical jobs.

This reviewer covers the specified independent checks on pinned synthetic
archives. It is neither a new full-physics acceptance gate nor an
authenticated published-data reproduction or clinical validation.
