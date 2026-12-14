# VAL-09h7b: targeted B3 recovery without repeating B2/B4

PR #74 originally ran three independent published-case campaigns in workflow
49273332580. B2 job 151606453975 passed (independent receipt in main via
PR #84); B3 job 151606453870 failed before a complete beat at all five
levels; B4 job 151606453927 was still running at the alignment check.
The original run is not cancelled or resubmitted.

The automatic PR workflow now selects only B3. It is deliberately blocked
until the prescribed-pressure correction (PR #83) is merged and present
in the actual checkout, with its adapter and regression source unchanged.
The actual recovery build must pass the small native 0D adapter regression
before executing the long case. B2 and B4 can be explicitly selected via
workflow_dispatch only; no automatic rerun of their original trajectories
is scheduled. Preserve the original B4 result, even if failed.

Recovery downloads the original failed B3 artifact 16747742085, verifies
its exact ZIP SHA-256, and uses prepare_boileau_b3_retry.py. It copies the
original five registered cases, their geometry, inlet, author reference
files and mapping bytes. The original plan and failed qualification are
retained under prior/. Only the new executable hash and source revisions
(and the corresponding effective-configuration hashes) change. Upstream
Cardio0D and Cardio1D pins must be unchanged. The source revision and
executable must differ from the original failed run. Never import partial
old native output into a new successful qualification.

The new B3 run uses the same five grids, cycles, reference intervals,
signed flow convention and unchanged numerical acceptance gates. The
aggregate PR gate requires new B3 success and original B2/B4 job success;
those are distinct revision-specific records, not a qualification of all
three cases on a common later solver build. A failed or incomplete gate
must remain visible, not silently treated as a pass. Do not update the
recovery branch just to retrigger an already running or accepted recovery.

## Local preparation verification

The preparation script was actually exercised against the downloaded
original failed B3 ZIP on this development turn, using dummy *test-only*
new source and binary hashes in a temporary output directory. It copied
40 immutable input/reference/provenance files byte-for-byte; each of the
five effective configurations differed only in new source/build provenance.
Five invalid requests were rejected: modified ZIP bytes, an existing
output directory, unchanged source revision, changed upstream pin, and
unchanged executable digest. No native solver was executed and the dummy
test provenance was not published as a qualification receipt.

Exact executed script SHA-256:
ce1e5387843df24a49c17d9b42fc8beff41b62fdc61ae2f44d2bcb9df6535a03
(Git blob 5a43c6dcfa1a2abb2954464518805cbc1ab968b9).

## Completed recovery and independent offline review

The recovery workflow [49299538071](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49299538071)
completed successfully. Its PR head is
`d1b6e3ef8c03e7985f6e45129516332fd0364b09`, while the actual tested
merge checkout recorded in every numerical configuration is
`782fa74e82a5ea5017e73433bf410400f62a01cc`. Preserve that distinction.
The Cardio0D and Cardio1D revisions remain
`01d285332ca03dda19558f3aeb7b230e3ce13f57` and
`bdcadfe75d8cf5201c5008143ec2ad5d664f0e71`, respectively. The retained
adapter test log records the prescribed-pressure BE regression passing
before the new long trajectories.

`validation/review_boileau_b3.py` independently reviewed the actual new
artifact 16760619368 (289,350,565 compressed bytes; SHA-256
`615a4cac6d9e00a03d02d6c07c6f2a65d19e2062b881c0f1f49f96d02dcfa8ee`).
It imports no production solver, mapper or auditor and streams the large
window CSVs directly from ZIP. Thirty small regression controls passed,
including altered clocks, signed transport, cumulative mass, capacitor
history, reference limits and retry provenance. No original trajectory
was recomputed during the review.

All five resolutions passed independent checks over 2,880,000 accepted
windows. The reviewer reconstructed the inlet, terminal backward Euler
recurrence, signed domain exchanges, native and total inventory, sampled
waveforms and periodicity. It also verified the old failed qualification,
40 unchanged input/reference/provenance files, and the five effective
configurations whose only changes are source and executable identity.
The new full trajectories start from their registered initial state;
incomplete old outputs are not treated as successful evidence.

| Quantity | Independently recomputed result | Unchanged gate |
|---|---:|---:|
| Fine midpoint pressure RMSE | 35.22425968 Pa | 162.89621418 Pa |
| Fine midpoint flow RMSE | 6.72317827e-7 m3/s | 9.26569394e-6 m3/s |
| Pressure / flow spatial order | 1.84709 / 1.83779 | at least 0.5 |
| Pressure / flow macro-time order | 0.99047 / 0.95958 | at least 0.5 |
| Maximum cumulative inventory defect | 2.38599234e-14 m3 | 1e-12 m3 |
| Worst final-three-beat relative L2 difference | 1.13550400e-6 | 1e-3 |

The original FVM table ends at 19.999 s, before the README endpoint
20 s. The already frozen reference uses the last completely bracketed
forcing-aligned beat, `[19*T, 20*T] = [18.145, 19.1] s`, with
`T = 0.955 s`. The reviewer independently reconstructed that exact
registered interval, with no phase fitting or extrapolation. The
registered reference and inlet samples matched the independently mapped
author bytes exactly.

The full receipt, source/build identities and member hashes are in
`validation/receipts/boileau-b3-independent-review.json`. This closes the
failed B3 recovery gate on its recorded revision. B2/B4 retain their own
earlier evidence and were not rerun. It does not qualify every benchmark
on a common new build, internal-substep instrumentation, a GUI package,
or clinical use.
