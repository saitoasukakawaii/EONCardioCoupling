# Native 0D–1D Y/RCR qualification

This is a new synthetic verification case, not a paper reproduction or clinical validation. It connects three distinct native EONCardio0D BE RCR circuits to the three external ports of a real bifurcating native EONCardio1D network. The source/loads use prescribed remote reservoirs (10400, 9700, 9400 Pa), distinct R1/R2/compliance values, and a common initial pressure of 10000 Pa. The topology is checked against native port nodes 1, 3, 4. The native 1D network uses the existing pinned source and state overlay, not a replacement reduced tube.

Each run uses 64 indexed macro-windows of 50 microseconds. Both held and linear pressure exchange are required. The 0D solver advances one BE substep per window; the 1D solver must accept one actual CFL-admissible FV substep, making its pressure-work quadrature independently auditable. No tolerance or kernel is changed. At the midpoint, an independently constructed mixed system restores the checkpoint and repeats the next window exactly.

## Independent acceptance

For each 0D storage pressure S, capacitance C=1/E, junction pressure P and fixed reservoir F (all pressures in mmHg), the exact BE update is

    S_new = (C*S_old + dt*(P/R1 + F/R2)) / (C + dt*(1/R1 + 1/R2))
    V_port = dt*(P-S_new)/R1 * 1e-6
    V_external = dt*(F-S_new)/R2 * 1e-6

The Python audit reconstructs these from exported accepted-state samples, plus the compliance update, individual domain and junction volume ledgers, native FV inventory, and global inventory corrected for external reservoir flow. For this one-substep fixture, native inward pressure work must equal inward volume times held endpoint pressure or linear-ramp midpoint pressure. Positive volume enters each domain; no fitted phase, scaling, or inferred instantaneous flux. Both cases require nontrivial native exchange and the expected reservoir directions.

The prespecified limits are 1e-6 mmHg for the BE pressure oracle, 2e-15 m3 for BE port/reservoir volume and local domain/native volume balance, 1e-15 m3 for junction exchange, 2e-12 m3 for compliance volume, 2e-13 m3 for global inventory, and 2e-12 J for native pressure work. These are test acceptance tolerances, not solver tolerances. The report stores actual maxima, status, per-mode transport and raw evidence SHA-256. Strict schema, time continuity, finite values, complete windows, and expected direction are required. The arithmetic self-test includes corrupted exchange, missing row and duplicate header rejection; it is not native solver evidence.

```sh
cmake --build build-native --target test_native_y_rcr --parallel 2
ctest --test-dir build-native -R '^coupling_native_y_rcr$' --output-on-failure -V
python3 tools/verify_native_y_rcr.py --self-test
python3 tools/verify_native_y_rcr.py build-native/native_y_rcr.csv build-native/native_y_rcr_audit.json
```

CI uploads raw CSV and the audit JSON. Qualification remains pending until actual native execution and audit succeed. This does not qualify multi-substep pressure work, full-field Y/RCR Newton, mesh/time convergence, physiological accuracy or published reference waveform reproduction. The historical periodic and closed-loop qualification receipts are not replaced.
