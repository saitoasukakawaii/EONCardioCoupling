# COUPLE-VAL-08e3a: discrete energy audit of the archived continuous beat

Stacked on VAL-08e1/e2 (#60). No solver or existing acceptance tolerance
changes. Use the exact existing raw beat CSV and its passing audit JSON;
verify their SHA-256 match and rerun the prior independent waveform
audit before evaluating energy. There is no second native simulation.

For each compliant 0D node let x=V-V0 and U=E*x^2/2. With BE, in native
mmHg/mL units (convert by 133.322387415 * 1e-6 J per mmHg mL),

    delta U = p_new*delta V + 0.5*(E_new-E_old)*x_old^2
              - 0.5*E_new*(delta V)^2

The signed active input is 0.5*delta E*x_old^2, and the BE numerical
dissipation is nonnegative. Branch dissipation uses R*q_new^2*dt;
check independently against delta p*q_new*dt. Sum the storage identities,
both domains' resistive losses and actual inward port pressure work.
Audit delta U - active + BE dissipation + R dissipation - port work = 0
per step and cumulatively, on both full and reduced trajectories.
Reconstruct each of the four interface pressure-work mismatches using
raw signed 0D exchange and native FV pressure work.

For 1D also report cell-centred kinetic energy rho*Q^2/(2*A) integrated
over each cell, and the static-wall pressure potential integral from A0
to A. Use the pinned artery/vein laws and material constants for the
4+4 cell, uniform, elastic fixture. The arterial primitive includes the
reference pressure Pd; its change is a diagnostic, not necessarily
positive absolute elastic strain energy. The venous primitive integrates
K*((A/A0)^10-(A/A0)^(-3/2)). The remaining pressure work minus storage
change is explicitly *unresolved*: raw CSV lacks face kinetic-energy
transport, viscous friction, numerical flux dissipation and source-work
receipts. Do not equate this residual to physical dissipation or claim
full FV/global energy closure. Inertial or dynamic valves and multirate
pressure work are outside this source-bound audit.

Local dependency-free algebra self-test: 432 constructed BE cases,
maximum energy identity residual 5.0686452e-18 J; 10 wall primitive
derivatives checked, maximum difference 9.8082728e-07 Pa; three invalid
FV inputs rejected. These are arithmetic checks, not native beat evidence.

    python3 tools/verify_native_biventricular_energy.py --self-test
    python3 tools/verify_native_biventricular_energy.py biventricular_beat.csv biventricular_beat_audit.json biventricular_energy_audit.json

Lightweight PR CI only runs arithmetic and syntax checks. After #60
produces a passing archive, an opt-in workflow can reuse that successful
run's artifact by ID and exact head SHA (once the workflow exists on the
default branch), or run the command locally on the archive. Native
energy acceptance remains pending an actual passing beat artifact.
