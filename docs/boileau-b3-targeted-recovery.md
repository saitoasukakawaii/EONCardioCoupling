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

The new B3 recovery workflow and native integration require their own CI
results; the successful preparation test does not establish that the BE
pressure correction resolves the original native line-search failure.
