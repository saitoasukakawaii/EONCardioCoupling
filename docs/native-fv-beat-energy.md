# COUPLE-VAL-08e3b2b/b3: full-field cardiac FV energy accounting

Depends on the multivessel ledger in VAL-08e3b2a. This new opt-in fixture
adds previously unavailable face-flux and source data to every accepted
window of the synthetic ideal-valve cardiac beat (0.8--1.6 s). The original
beat driver and solver paths are not modified. Its already validated
standalone test is not explicitly rerun by the dedicated workflow. The
new test necessarily executes a fresh instrumented trajectory to obtain
the missing flux data, and reruns its independent raw-data checks.

## Evidence

The diagnostic native clone starts at the actual full-field predecessor,
uses the accepted pressure commands and captures native serial FV scratch
data for both vessels. The accepted full-field A/Q state is saved separately
from the explicit native replay. The two states must agree to the original
native acceptance tolerance (area abs 1e-15 m2, flow abs 1e-13 m3/s, relative
2e-8). The diagnostic replay is rolled back; it does not replace the accepted
trajectory. Native port exchange and pressure work must agree with the
accepted coupling report. The original full/reduced beat ledger and audit
remain required. The new CSV identifies each window, vessel and cell;
the independent audit binds exact preceding and accepted A/Q and the time
grid to that ledger. Missing, extra or corrupted rows must fail.

## Discrete energy identity

For the explicit FV replay, sum the discrete-gradient contraction of actual
mass/momentum flux and friction source. Report physical pressure work,
kinetic transport, sampled friction, flux/reconstruction defect and source
quadrature difference as distinct terms. Define the acceptance correction
as the difference between accepted and replay endpoint energy. It is not
physical or numerical dissipation. The accepted storage delta equals replay
storage delta plus this correction. Test telescoping storage against the
initial and final fields. Require the existing independent 0D BE energy
audit to pass on the same beat.

With inward-positive work, the combined residual is

    delta(U_0D + H_FV) - activation + BE_loss + R_loss
      + sampled_FV_friction + flux_defect - source_difference
      - kinetic_transport - acceptance_correction - interface_work_mismatch

where interface_work_mismatch is W_0D + W_FV_pressure. This is a signed
discrete accounting identity; neither the reconstruction defect nor the
acceptance correction is presumed nonnegative. Pressure coupling alone
does not imply cancellation of kinetic transport.

Use the existing single-window FV tolerances. New preregistered cumulative
gates are 2e-8 J for contraction L1, each interface work L1 and telescoping
storage, 2e-7 J for acceptance correction L1 and system residual. No
existing solver/verification thresholds are relaxed. The audit also
injects seven malformed or corrupted evidence variants. The limits,
terms, two CSV digests and original receipt digest are recorded.

## Acceptance boundary

The dedicated workflow builds and runs the new native target using the
three pinned overlays, then archives the raw evidence and both audit
receipts. Source changes are implemented, but compilation, actual numerical
results and all new gates remain pending CI. This is not an entropy
stability result, convergence to a periodic orbit, viscoelastic or junction
energy qualification, or published/physiological validation. Do not merge
the dependent PR until the multivessel prerequisite and new CI pass.
