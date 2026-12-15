# VAL-10c3a — complex seven-vessel native full-field periodic qualification

Extend the accepted VAL-10c2 29-cell (3/4/5 cells per vessel) synthetic
systemic–pulmonary graph to a continuous sampled periodic orbit. Use the
same pinned Cardio0D and Cardio1D state-overlay dependencies. The previous
phase-probe test and accepted finer reduced-only trajectories are unchanged.

The new reduced preparation uses the same coarse physical graph, held
pressure, 0.8 s period, 40 phase bins, nominal maximum step 0.0008 s,
and at most 100 beats. It must converge with two consecutive phase-matched
comparisons. Preparation is not counted as a full-field qualification.
Clone its accepted state once into FullFieldCoupler. Archive the initial
checkpoint and continue only the simultaneous native full-field solver
with nominal maximum step 0.00015 s, a 0.4 native CFL cap and up to 20
complete beats. No reduced reseeding/fallback is used after the handoff.
The existing production periodic driver can retry or shorten subwindows;
this protocol does not claim strict one-native-substep coverage.

Record all sampled initial and endpoint native 0D pressures, volumes,
branch flows, current FV A/Q fields, external cumulative volume, native
1D volumes, every junction pressure, and phase-bin mean inward port flow.
No dynamic valve, pericardial or viscoelastic history is silently omitted.
The registered graph uses ideal valves and elastic fixed fields. The
older 1D overlay lacks native coordinate diagnostics, so reconstruct
inventory from actual cell counts and registered uniform lengths.

The fixed scaled phase comparison is abs(delta)/(atol+0.001*max(abs(a),
abs(b))). Pressure atol is 0.01 mmHg, port flow 1e-9 m3/s, 0D volume
5e-9 m3, 0D branch flow 1e-8 m3/s, FV area and flow 1e-9 in SI.
Reconstruct sampled convergence for both stages, bind the full initial
state to the last reduced phase, independently check chamber/branch and
pressure-port equations, phase-bin domain and junction balances, total
inventory, zero independent supply and positive systemic/pulmonary
transport. Use existing engineering limits, including 1e-9 m3 cumulative
inventory, 1e-11 m3 bin domain defect and 2e-7 m3 + 0.5% beat transport
agreement. Six corrupted actual evidence variants must be rejected.
A full-field converged checkpoint is preserved for later VAL-10c4;
its header and time are checked here, not restart equivalence.

Dedicated CI builds the new executable only. A bounded solver runtime
leaves time for uploading partial evidence on normal timeout/failure.
Ordinary PR CI may run separately. Native build and numerical acceptance
are pending. VAL-10c3b matched full/reduced whole-beat comparison,
VAL-10c4 independent restart/energy work, finer spatial convergence and
clinical qualification remain separate gates. No tolerance changes.
