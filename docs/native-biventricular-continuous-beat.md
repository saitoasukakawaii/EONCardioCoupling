# COUPLE-VAL-08e1/e2: continuous native biventricular full-field beat

Stacked on #59. New verification only; no production solver changes or
relaxation of existing gates. Use the same synthetic four-chamber,
four ideal-valve heart, systemic bed, and 0.1 m native artery/vein as
the phase fixture, but 4 cells per vessel to bound dense-reference cost.
This is a distinct coarse-grid qualification, not a converged spatial
solution or an anatomical model.

Advance one reduced native beat from 0 to 0.8 s for a common predecessor.
Thereafter the full-field and reduced Newton paths independently advance
from 0.8 to 1.6 s on the same held-pressure grid, with one BE and one
CFL-admissible FV step in each macro-window. The step limit is 0.0008 s
and 0.4 times the smaller of the two current native CFL limits. The grid
lands on 1.2 and 1.6 s, without reseeding the reduced trajectory from full
fields or silently falling back from full Newton. At 1.2 s restore into
an earlier full-field clone and replay one step exactly. All accepted
full-field states are checked against committed p/v/q and A/Q.

One ordered raw CSV includes the common initial state and both complete
trajectories, actual signed exchanges, pressure work, all 0D p/v/q, FV
A/Q, native inventory and external supply. Independent Python reconstructs
time-varying elastance, all ideal valve laws, compliant node balances,
domain and interface exchange, geometric FV inventory, cumulative closed
inventory and pressure work; compares full/reduced trajectories at the
same physical times; and requires all four valves to open and close,
positive forward ejection/filling and net systemic transport.

Beat metrics integrate right-endpoint valve flow to obtain ejection
and filling, mean ejection rate (L/min), ventricular net volume change
and its mass balance, volume extrema, and signed PV path work
(-sum(p_new * delta_V), converted to J). Also report each valve's
dissipation from pressure drop times flow. A transient beat need not have
equal LV/RV stroke volumes or a closed PV loop; do not enforce or claim
periodic convergence, use volume excursion as ejection, or close the PV
path artificially. Report native waveform and metric differences, not
clinical reference ranges. Seven evidence mutations must fail.

The dependency-free beat_metrics.py right-endpoint arithmetic and invalid
input self-test was executed locally on the exact uploaded blob. This is
not native coupled numerical evidence. All integrated numerical gates
remain pending CI. Long CTest is opt-in and a dedicated path-filtered
workflow builds and runs only the new case, not the already accepted
numerical cases.

    cmake -S . -B build-beat ... -DEON_COUPLING_LONG_BEAT_VALIDATION=ON
    cmake --build build-beat --target test_native_biventricular_beat --parallel 2
    ctest --test-dir build-beat -R '^coupling_native_biventricular_beat$' --output-on-failure -V
    python3 tools/verify_native_biventricular_beat.py build-beat/biventricular_beat.csv build-beat/biventricular_beat_audit.json

Inertial/finite-loss four-valve beat, adaptive multirate beat, field
resolution convergence, full energy budget, periodic steady state and
external literature validation remain separate gates.
