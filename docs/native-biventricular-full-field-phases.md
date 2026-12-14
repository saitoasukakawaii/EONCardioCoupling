# COUPLE-VAL-08d1/d2a: phase-resolved active biventricular native 0D–1D full-field windows

Stacked on VAL-08c (#58); predecessors must qualify before merging. This
adds verification only, with no production changes or solver tolerance
relaxation. Use the existing synthetic native_fixture.hpp four-chamber,
four-ideal-valve heart, pulmonary resistance, systemic bed, and two
20-cell native artery/vein vessels (0.1 m each). Four interface pressures
couple the three domains. No anatomical or physiological calibration
is claimed. The ideal-valve case is distinct from a future inertial or
dynamic-valve complete heartbeat.

One reduced BE/native FV trajectory provides accepted predecessors at
0.08, 0.24, 0.44 and 0.68 s of a 0.8 s cycle. At each phase take three
consecutive simultaneous full-field Newton windows, alternating held,
ramp, held. Use h=min(0.00015,0.2*maxDt) with exactly one BE and one FV
substep in both algorithms; use the *same accepted full-field predecessor*
for a separate reduced Newton reference at each window. This isolates
discrete solver parity rather than comparing different temporal grids.
One middle-window checkpoint is restored into an earlier clone and its
continuation must replay exactly. No warmup trajectory is represented as
new full-field acceptance, and the 12 windows are not a complete beat.

Three CSVs retain raw accepted predecessor, full-field endpoint and
reduced endpoint p/v/q, all native A/Q cells, integrated inward volume,
interface pressure and FV pressure work. The independent Python audit
reconstructs cardiac elastance (pinned native time law), ideal valve
branch flow, every compliant node's volume equation, both 0D domain
ledgers, junction signs, 1D geometric cell inventory and native work.
It checks pressure, field and exchange parity and cumulative total
inventory within each uninterrupted segment. At least one valve must
be sampled in both open and closed states. Seven mutations of actual
evidence copies must fail; digests, actual maxima, valve sample counts
and phase bounds are reported. Raw files and the audit are uploaded by
the existing native CI job; no second numerical run for the Python audit.

Build and execute:
    
    cmake --build build-native --target test_native_biventricular_full_field --parallel 2
    ctest --test-dir build-native -R '^coupling_native_biventricular_full_field$' --output-on-failure -V
    python3 tools/verify_native_biventricular_full_field.py build-native/biventricular_ledger.csv build-native/biventricular_zero.csv build-native/biventricular_cells.csv build-native/biventricular_audit.json

Actual integrated native execution and audit remain required. Complete
continuous full-field heartbeat, all four valve transitions within that
beat, independent stroke volume/PV loop, adaptive/multirate closed-loop,
long-time periodic orbit and literature validation are still separate gates.

## CI diagnosis and indexed phase clock

Run 49234541686, native job 151466143887, failed before the first full-field
window. Its archived LastTest.log reported native 0D pressure Newton failure
at 0.080000 s; all three biventricular CSVs contained only their headers.
The prior nominal-step accumulation reaches 0.07999999999999974 s after
200 steps of 0.0004 s, leaving a 2.636779683484747e-16 s BE interval.
Replace accumulation with indexed phase endpoints, enforce a 1e-9 s minimum
warmup/retry interval and require exact clocks at each target. A dependency-free
C++17 self-test of the same uploaded header passed 4002 indexed steps over
seven phase boundaries, including the failing first phase, and rejected a
microscopic interval. No Newton tolerance or acceptance gate is relaxed.
The actual native rerun remains required; the arithmetic reproduction is
strong evidence for the scheduling cause, not proof of complete native parity.
