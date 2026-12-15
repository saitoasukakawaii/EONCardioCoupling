# VAL-10c4b2a — native internal-junction FV diagnostic prerequisite

The existing optional FV ledger rejects any connected internal junction.
The complex seven-vessel fixture contains an arterial bifurcation. Extend
only the opt-in serial single-step observation path on the same old pinned
Cardio1D state + ledger + multivessel overlays. Preserve ordinary solver
kernels, topology solve, numerical tolerances and existing tests. The new
overlay registers each vessel endpoint from actual native topology,
distinguishes external vs internal faces, and records the actual A/Q star
states and static pressure along with native scratch mass/momentum fluxes,
predictor and RHS. It continues to refuse transport, viscoelasticity,
nonuniform coefficients, terminal resistance, ramps, subcycling and
parallel observation. No production default or GUI policy is changed.

Use a new three-vessel 3/4/5-cell arterial Y, with three native BE RCR
loads. Use 800 reduced preparation windows (16 ms at the nominal step) so the
inlet disturbance reaches the bifurcation. Require peak absolute window
volume above 1e-14 m³ on each internal leg. Audit sixteen new
simultaneous full-field windows; single native FV step per window,
max 20 microseconds with a 0.15 CFL cap. Diagnostic clones start from the
actual accepted predecessor, use the accepted pressure commands, and
rollback. An ordinary trial on the restored clone must exactly reproduce
the diagnostic endpoint and port receipts, with no diagnostic allocation.
Accepted full-field fields may differ from the explicit replay only
within the existing native acceptance tolerances. Unsupported commands
must refuse without mutating the accepted checkpoint. This new short
test is not a rerun of an accepted long trajectory.

The independent auditor checks every native cell update, flux continuity,
coefficient, star face, momentum flux, pressure work and outer coupling
ledger. Reconstruct elastic-wall and kinetic storage, discrete-gradient
contractions, friction quadrature, reconstruction defect, signed
acceptance correction and telescoping storage. At the internal node use
out-of-vessel q and H=p/rho+u^2/2. Keep the actual legacy mass and total-head
defects; do not pretend equal static pressure or exact cancellation.
Report signed inward energy -rho*h*sum(H*q) and its bound from the
observed mass residual and head spread; verify the original native
mass/head thresholds. Internal defect remains in the volume accounting.
Use established cell, interface and energy tolerances, not fitted
thresholds. Seven corruptions of the actual evidence must be rejected.

The original #87 and #89 source/manifest and ongoing run remain untouched.
This prerequisite must compile and pass on the exact pins before it is
integrated into the full seven-vessel continuation. It is not validation
of a later conservative GUI junction policy, a venous internal junction,
complete 0D/FV system energy, entropy stability, or clinical use.
Native build and actual numerical evidence are pending at upload.
