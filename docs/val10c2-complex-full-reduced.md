# VAL-10c2 — complex native matched-grid full/reduced phase probes

This new engineering qualification is deliberately separate from the accepted
systemic–pulmonary periodic orbit (PR #76/#81) and the two-vessel full-field
continuous-beat fixture. It does not rerun those long validated trajectories
or make a new published/clinical accuracy claim.

## Registered setup

Use the registered seven-vessel, four-chamber, two systemic territory and
explicit pulmonary circuit. Divide each 1D vessel cell count by four
(3/4/5 cells, 28 cells total), keeping the geometry, circuit, material
parameters, initial volumes and native BE physics unchanged. The graph
compiler writes the exact manifest. The native fixed-field comparison uses
the same documented pinned 0D and older 1D state/tangent overlay as the
existing full-field continuous-beat test. That old 1D interface lacks
physical cell-center and static-pressure diagnostics: the independent FV
inventory reconstruction uses the registered uniform lengths and actual
array cell counts, not a claim of native coordinate verification.

Advance a new reduced warmup trajectory only to four phases: 0.1, 0.3,
0.5, and 0.7 s. At each phase clone the accepted physical state to two
independent numerical systems. Compare sixteen continuous accepted
macro windows per phase (64 paired windows total) using held pressure,
h=min(5e-5 s, 0.4 times the smaller actual native CFL limit), and a 0D
maximum substep of 0.0002 s. Both paths must actually accept exactly one
native BE/FV update per domain per macro window. No retries, local
reduced reseeding or full-field fallback are permitted within a probe.
The reduced warmup is distinct from, and does not represent, the archived
periodic baseline. This compares local short trajectories, not a complete
continuous beat or periodic orbit.

The full-field solver uses the scaled simultaneous dense reference
linear solve and independently converged reduced interface solver. Existing
nonlinear tolerances are used; the comparison does not change production
math. Verify the accepted 0D p/v/q and FV A/Q against the globally solved
field unknowns. The original raw output retains all four probe initial
states, accepted windows, port exchange and native 1D pressure work, domain
substep counts, external increments and all native pressure/volume/flow
and current/previous-area channels.

## Independent gate

The Python auditor imports no production or existing verification kernel.
It reconstructs node and branch laws (Liang active elastance, passive C,
R, unilateral ideal valve), endpoint BE mass balance, massless junction
and pressure-port equations, FV inventory from actual cell arrays and
registered uniform geometry, each interface volume and held-pressure
native work, and whole closed-system inventory drift.

Comparison limits are fixed in the independent auditor: interface pressure
0.05 Pa, native 0D pressure 0.001 mmHg, volume 0.0001 mL, 0D flow
0.005 mL/s, FV flow 1e-9 m3/s, FV area 5e-11 m2, integrated exchange
1e-12 m3, and paired pressure work 1e-8 J. Individual physics and
conservation gates are also fixed; do not loosen them in response to
the numerical results. Initial snapshots must agree exactly. Nonzero
transport, Newton execution, and open/closed valve samples are required.
If a native run passes, five deliberate raw-evidence corruptions must
be rejected before the final receipt is issued.

## Reproduce

Build only the opt-in target, with the pinned upstream 1D checkout and
state overlay applied and pinned upstream 0D checkout as in
.github/workflows/complex-full-reduced.yml:

    cmake -S validation/complex_full_reduced -B build-probes \
      -DCMAKE_BUILD_TYPE=Release \
      -DEON_CARDIO1D_SOURCE_DIR=/absolute/path/to/upstream-cardio1d \
      -DEON_CARDIO0D_SOURCE_DIR=/absolute/path/to/upstream-cardio0d
    cmake --build build-probes --target test_native_complex_full_reduced --parallel 2

Use the workflow's registered coarse graph and manifest generation, then:

    build-probes/test_native_complex_full_reduced evidence/manifest.json evidence/raw
    python3 validation/audit_complex_full_reduced.py evidence/manifest.json evidence/raw evidence/qualification.json

The first native CI run is required before accepting any numerical result.
The dedicated workflow preserves original source/overlay/binary provenance,
raw outputs and logs even on failure. It builds only the new benchmark.
Ordinary repository CI may still run separately.

## Boundaries

This is VAL-10c2 local same-discretization verification, not VAL-10c1
independent spatial/temporal convergence, native full-field periodic
convergence, complete discrete energy equality, or a complete Mynard
reproduction. A failed branch or nonsmooth tangent is to be investigated
against the preserved original evidence, not bypassed by switching solvers.
