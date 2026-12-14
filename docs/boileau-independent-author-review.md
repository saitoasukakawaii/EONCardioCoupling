# VAL-09h6a — independent author archive and phase coverage review

The author-data job of the new external Coupler campaign, PR #74, succeeded.
The actual artifact was downloaded and reviewed locally, without importing
the project mapper, native solver, or previous numerical acceptance receipt.

- Source run: https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273332580
- Artifact: 16745860186 (original-boileau-archive)
- Source head: 9f197e18ace10ac8267f4372150fd36a5f387cc6
- Original artifact ZIP SHA-256: 25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b
- Dataset DOI: 10.6084/m9.figshare.1586944.v1; CC0
- Exact executed reviewer Git blob: 8bdf3fcf9cb99257980796dbb9f41849b2b08e24
- Reviewer SHA-256: b128cdd091f64c40a760a0df8f2ebd88a58ab2f19a1636bb8b09184100997cc6
- Actual machine-readable receipt: validation/receipts/boileau-author-review.json
- Receipt SHA-256: c14e317b3f6b144f6a16bdef9aa3d323f7e3daaac06a0cb93e5cbcb28100cb1c

## Executed checks

All seven publisher files (six case ZIPs and the consolidated README) match
the retained publisher metadata's file IDs, sizes, MD5 values and the
intake receipt SHA-256 values. All 108 non-directory members of the six
source ZIPs match their derived archive members byte-for-byte. Recomputed
text-member aggregate digests agree with the prior Wiley mapping receipt.
This last check is not a fresh comparison with the original Wiley ZIP,
which was not available in this session.

A separate restricted AST evaluator reconstructs the three original inlet
Fourier formulae and integrates the SI flow over each prescribed period.
The author FVM observation tables are parsed independently. A complete
phase-aligned reference beat is selected deterministically inside their
actual source support. No phase fitting, extrapolation, forced periodic
closure or pressure/flow amplitude adjustment is performed.

| Case | Period (s) | Selected absolute interval (s) | Integrated inlet (mL/beat) |
|---|---:|---|---:|
| B2 | 1.1 | 8.8–9.9 | 7.15 |
| B3 | 0.955 | 18.145–19.1 | 98.446175 |
| B4 | 1.1 | 28.6–29.7 | 8.78383 |

For B3, the author's README reports 19.045–20.0 s, while the actual
reference table ends at 19.999 s. The existing registered comparison
selects the last complete beat aligned to integer multiples of the inlet
period instead: 18.145–19.1 s. This is a documented phase-selection
difference, not a modification to the source waveform, and must not be
adjusted after examining solver results. The receipt records both intervals.
For B4, floating-point representation introduces a near-coincident endpoint
knot at approximately 29.7 s; the existing phase extraction retains a
strictly increasing grid. Its original values remain preserved.

The independent review also computes the predeclared absolute RMSE limits
from the actual source peaks and the signed per-beat reference flow.
In particular, B3 and B4 inlet waveforms have genuine reverse-flow portions.
They must not be clipped or replaced by a positive-only approximation.

## Negative controls executed locally

A one-byte modified artifact, out-of-support interpolation, duplicate
reference timestamps and an untrusted inlet expression were each rejected.
The original archived bytes were not modified.

Reproduce with the exact GitHub artifact ZIP (not a repacked ZIP):

```bash
python3 validation/review_boileau_source.py \
  original-boileau-16745860186.zip new-author-review.json
```

## Remaining qualification

This closes an independent source-byte and phase-coverage review for the
registered B2–B4 comparison. It does not establish the fifteen new external
native trajectories, numerical accuracy, actual time/space convergence,
or original-paper equivalence of the solver. The B2/B3/B4 calculation jobs
were still queued during the review. Do not launch duplicate calculations
or alter acceptance limits before those jobs produce their evidence.
