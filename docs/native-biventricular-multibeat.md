# COUPLE-VAL-10a/b: continuous native multibeat and exported-field periodicity

Stacked on VAL-08e1/e2 (#60) at 241bcd2d056a3c1acdaaa3077e340c8e324b509e.
The pending one-beat PR is unchanged. This is a distinct opt-in extension:
no production solver edits, existing limits unchanged, and the default
one-argument executable and one-beat auditor retain their original scope.

After the same reduced 0.8 s warmup, choose 3–12 measured beats. Both native
full-field and reduced trajectories advance independently with the same held
pressure grid and one BE / one FV step per window, no reseeding or fallback.
Land exactly on each cardiac boundary and retain the original midpoint
checkpoint replay. No early stop: a specified cycle budget can fail periodic
acceptance. The existing raw p/v/q, A/Q, signed port volume, pressure work,
and conservation evidence are exported continuously. This adds no new
persistent end-beat checkpoint support.

The physical auditor first checks the entire continuous sequence against
the original per-window balances, full/reduced parity, original cumulative
inventory limit, CFL and restart checks. A separate periodicity audit
partitions at the exact declared 0.8 s boundaries (no phase fit). For each
of the two trajectories, compare every exported interface pressure, 0D
p/v/q, and FV A/Q channel using piecewise-linear interpolation on the
union of accepted phase grids. Integrate actual signed exchange / actual
window duration as piecewise-constant interval-mean flow into 40 fixed
phase bins, then compare the bin means. This preserves signed transport
and avoids spurious pointwise jumps from near-identical floating-point
phase boundaries. No flow rescaling, no fitted phase shift, no
interpolated integrated volume. Report the worst channel and phase
(or bin center for a port flow). State channels retain the pointwise
gate; port flow qualification is explicitly bin-resolved, not pointwise.

Normalize each absolute discrepancy by abs_tol + 0.001 times the maximum
absolute amplitude of the two compared channels. Predeclared absolute
limits (same units and magnitudes as the reduced periodic test for shared
fields): interface pressure 1 Pa; 0D p 0.01 mmHg, v 0.005 mL, q 0.01 mL/s;
FV A 1e-9 m2 and Q 1e-9 m3/s; port phase-bin mean Q 1e-9 m3/s.
Cycle net transported volume uses 1e-8 m3 plus 0.001 relative tolerance.
Require last two consecutive phase comparisons and net-port-volume
comparisons <= 1 scaled unit for both trajectories. Require endpoint
state closure and arterial-versus-venous net systemic volume closure of
the last three beats with the same scales. Each measured beat must have
positive systemic transport and exercise both states of all four valves.
Report per-beat ventricular filling, ejection, volume change, and signed
PV path work (BE right endpoint), not clinical target ranges. The initial
row of a beat is a state sample, not a second copy of the preceding
interval exchange. The physical audit SHA-256 binds the complete raw CSV.

Run only after VAL-08e1/e2 has passed native acceptance, using the same
pinned dependencies, configuration and build as that fixture:

    cmake --build build-beat --target test_native_biventricular_beat --parallel 2
    ./build-beat/test_native_biventricular_beat build-beat/multibeat.csv 3
    python3 tools/verify_native_biventricular_periodic.py --self-test
    python3 tools/verify_native_biventricular_periodic.py build-beat/multibeat.csv 3 build-beat/multibeat_audit.json

Retain the exact executable revision, build settings, raw CSV and audit.
If 3 measured beats fail due to a transient, a separately documented longer
budget (up to 12) may be attempted; do not relabel a failed run as pass.
The extra trajectory is not a replacement for the already queued single
beat, and no additional native run has been launched by this branch.

Local verification: the independent periodic script was compiled with
Python and its arithmetic self-test passed, on byte-identical Git blob
b5ab01ed892751494733bd09980c234e82f3f179. It exercises different phase
grids, conservative flow integration, near-identical grid boundaries,
incomplete/discontinuous evidence and synthetic whole-track acceptance/
rejection.
The extended C++ fixture and generalized physical auditor are not yet
qualified by a native multibeat run. Even a passing multibeat audit
qualifies only the exported coarse-grid physical states, not all hidden
solver history, asymptotic convergence, anatomy, or clinical accuracy.
