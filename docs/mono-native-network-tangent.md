# MONO-10g: complete-window multi-vessel arterial tangent

The single-vessel forward shadow is split into native predictor and flux
update. For each pressure direction, all vessel predictors run before
the actual native boundary solve. At the audited converged internal
junction, differentiate each reconstructed outgoing characteristic and
apply the local implicit junction Jacobian. Use the actual root area
and signed outflow as the primal flux state. Every vessel endpoint must
be assigned exactly once, either external pressure or internal
junction. The native solver then advances the original physical fields;
compare all shadow reconstructed and final fields before retaining
the derivative. The shared adaptive time direction follows the active
global minimum CFL limit, rejecting incompatible tied derivatives.

This opt-in path supports arterial networks (including the existing
elastic-interface opt-in for viscoelastic vessels), held and midpoint
ramp pressures. All terminal pressure columns propagate area, flow,
previous area, volume and work. The state receipt uses flattened
columns with explicit native vessel labels and offsets. The bounded
implementation falls back above 64 external ports or one million
cell-direction pairs. Mixed/venous internal junctions are deliberately
not enabled because the local junction derivative currently uses the
continuum characteristic slope rather than the discrete venous
quadrature derivative. Unsupported branches, invalid local derivatives
or shadow/primal discrepancies discard the entire macro-window
receipt; the native primal remains authoritative. No change to
accepted checkpoint schema or default FD fallback.

The new native three-vessel fixture is asymmetric, with one
viscoelastic daughter. Tests compare held and ramp multi-substep
trajectories with independent centered native replay, all state and
exchange columns, conservation derivative, nonzero cross-port response,
primal/checkpoint parity, layout and transaction semantics. The
existing local junction test now also requires the correct diagonal
single explicit-step terminal derivative. CI pending; no completed
network-wide qualification or performance claim.
