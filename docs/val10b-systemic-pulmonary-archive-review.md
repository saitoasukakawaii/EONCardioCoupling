# VAL-10b — independently verified systemic–pulmonary periodic archive

The new seven-vessel, four-chamber, two-territory synthetic loop in PR #76
has actually passed its dedicated native qualification workflow. This review
downloads the original artifact and independently recomputes the sampled
convergence and physical balance checks without calling the solver or
importing the previous acceptance implementation.

- Original run: https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273847436
- Artifact ID: 16748235110
- Artifact ZIP SHA-256: eb9b9939ea851a7329a3923600100c2ae5bc3bc740d28a398ebbeb469f90414b
- PR head: 21bd7debf1ea2c6a3392d3bab4652c3b9d7e8bd3
- Executed Coupling checkout (recorded PR merge revision): f721db02b467683f3f7d89a57748d34892a44c11
- Native Cardio0D: 01d285332ca03dda19558f3aeb7b230e3ce13f57
- Native Cardio1D: df4f7c765270efc3cefe40e0a614ce08832d5869
- Exact executed reviewer blob: dc6ff506023cd4ce5070e5e4e7b4c18465ee58c4
- Reviewer SHA-256: 4a2ab250fef9cbbb0b6f980aee4ba6cf92ea70a37062e6aacdbfba08a2db5008
- Actual receipt: validation/receipts/val10b-systemic-pulmonary-archive-review.json
- Receipt SHA-256: 2defbe1aaeaa7ecb7b162b2e9fe085476524bb5ddfbbf31c970342a319cbe28e

## Independent results

26 beats; 20,800 reported accepted windows, zero reported retries,
437 channels, 40 phase bins. The independently reconstructed scaled error
is 0.5294978662745694, at phase bin 21, channel d0_q_1.

| Quantity | Independent result |
|---|---:|
| Maximum phase-domain balance (m3) | 2.7009779649183753e-17 |
| Maximum final-beat global drift (m3) | 4.486428589745017e-16 |
| Maximum reported history drift (m3) | 1.043272185221461e-14 |
| Maximum interface-flow sum residual (m3/s) | 2.229699037166119e-15 |
| Passive capacitance pressure-law residual (Pa) | 5.4569682106375694e-12 |
| Maximum transport mismatch (mL) | 0.008624293394 |
| Predeclared transport limit (mL) | 0.338790395962 |

The physical storage reconstruction sums native 0D compliance/chamber
volumes and native finite-volume cell areas multiplied by the cell lengths.
For passive 0D capacitances the independently evaluated pressure law is
P = 133.322387415 * (V_mL - V0_mL) / C. Every interface is checked exactly
once against the actual compiled incidence map. The phase-mean port flows
are integrated as bin means, not treated as endpoint instantaneous flow.

The systemic net outflow is 27.7580791923 mL/beat (2.0818559394 L/min in
this synthetic circuit at 75 beats/min). The pulmonary inflow and return
are 27.7534745579 and 27.7558010816 mL/beat. The systemic territory split
is 63.87821818% / 36.12178182%.

The sampled ventricular pressure-volume diagnostic uses the previous
beat's actual endpoint followed by the 40 current-beat phase samples,
without forcibly closing the loop. Trapezoidal -integral(P dV) gives
0.2901709502 J (LV) and 0.0615503238 J (RV). These are coarse sampled
diagnostics, not the native BE/FV discrete energy budget and not clinical
normality claims.

## Reproduce without recalculation

```bash
python3 validation/review_systemic_pulmonary_archive.py \
  systemic-pulmonary-16748235110.zip new-receipt.json
```

Six local negative controls were actually rejected: changed archive bytes,
missing phase row, incorrect mesh coordinate, inconsistent convergence
receipt, corrupted port sign, and nonzero external supply.

## Next qualification boundary

The old PR #76 archive does not contain per-window native substep evidence,
so its reported accepted macro counts do not establish independent time/
space discretization convergence. VAL-10c needs new, distinct resolution
runs with the accepted-grid diagnostics from #70, and actual native
substeps accounted for separately. The existing accepted orbit must be
reused as a baseline where compatible; do not rerun it just to refresh
this receipt. The sampled pressure-volume diagnostic cannot certify
full-field energy or a monolithic-vs-reduced solver equivalence.
No original Mynard full-circulation reproduction is claimed.
