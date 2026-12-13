# COUPLE-16–25 development qualification

The baseline COUPLE-01–15 PR was merged after its four CI jobs passed. The native source import is now available: EONCardio1D caad57ca3867f4d99970c590519f59176d390bbc (full source snapshot), with the accepted-state clone patch applied only in the test checkout. Native source is not vendored. EONCardio0D stays pinned at 01d285332ca03dda19558f3aeb7b230e3ce13f57.

This change adds native build/adapter and one-period synthetic biventricular artery/vein closed-loop CI. The test checks port ordering, synchronized time, finite-volume storage balance, junction volume residual and net directional transport. Qualification is pending until CI completes; this is not periodic steady state or published physiological validation. The native 1D main branch is not modified.

Remaining: phase-matched periodic convergence, native high-order waveform and internal-state checkpoint, published waveform reproduction, PETSc backend, real EONSim-new CFD/FSI integration. Do not claim these based on generic mocks.

## COUPLE-20: periodic convergence

The header-only periodic driver compares all fixed phase samples from consecutive beats: endpoint interface pressure, interval-averaged signed port flow, and caller-specified state channels with explicit units/tolerances. It steps exactly to phase boundaries, rolls back an incomplete beat, and requires consecutive passes. It does not declare physiological periodicity solely from pressure or inventory. The forced RC test checks nonconstant periodic convergence, repeated stable orbit, phase-dependent drift and failure rollback. Native field-level observation and volume calibration remain separate gates.

## COUPLE-21 and COUPLE-25: staged ramp and native 0D restart

BE 0D evaluates a linear prescribed-pressure ramp at each substep right endpoint. Native 1D evaluates the ramp at the midpoint of CFL-bounded subwindows and integrates the actual native volume/work; failure rolls back the complete window. This is a conservative approximation, not a proven higher-order method. Variable-pressure RK4 deliberately fails closed until upstream exposes stage-time boundary functions. Added native 0D versioned checkpoint identity covering all upstream configuration fields, state vectors, actual port pressures, clock and external ledger; coupled restore checks the outer and adapter clocks before commit. Native BE/RK4 restart replay and BE ramp recurrence are included in CI. Native 1D persistent fields and cross-build portability still need qualification.

### Initial native qualification receipt

Run [49114073119](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49114073119) built both native solvers and passed the native artery/vein adapter test. The closed-loop test failed at t=0.800000 with a 0D pressure Newton error. The accumulating `time += 0.0004` schedule can leave a roundoff-sized last interval; this change uses indexed phase endpoints and records raw per-step exchanges and inventories. The independent Python audit reconstructs all three domain ledgers and four junction balances. The corrected run must pass before closing the loop acceptance gate.

## COUPLE-23: PETSc interface solver

Optional real-double PETSc SeqAIJ/GMRES, with Jacobi or ILU and an independent true residual check. The caller initializes/finalizes PETSc; the default build remains dependency-free. It operates on PETSC_COMM_SELF, not a distributed FEM/FSI matrix, and does not claim a scalable distributed preconditioner. CI compares both preconditioners to the dense reference on a 32-node coupled network. Push CI now runs on main only, while PR CI covers feature changes to avoid duplicate runs.

## Native 1D persistent state (COUPLE-25 continuation)

Pin the imported main revision 2515d1f1d9487499c12ac8f14ae8bebbd9868ba6, which exposes accepted area, flow and previous-area fields. The checked overlay adds clone and versioned persistent replay of the full existing SavedVessel snapshot (12 numerical arrays, viscoelastic area history, face values, characteristic speed, C0D and bad-cell marker), accepted time, last step size, step counter, inventory and CFL limit. Configuration YAML is bound exactly, so changed geometry, constitutive parameters, or solver controls are rejected. Restore parses into a separate native instance, verifies shape, finite/positive physical state, recomputed volume and CFL, then swaps; the outer adapter also validates the coupled clock and pressure-work history. The test exercises exact roundtrip, native artery/vein continuation, truncated-payload rollback, changed geometry rejection and full-coupler checkpoint replay. Scope is the accepted external-port configuration with transport/ADIOS2 disabled, same build and configuration; cross-build and unsupported boundary types are not qualified. Viscoelastic history is stored but an elastic-interface viscoelastic replay case remains to be added.

## COUPLE-20: native field-level periodic qualification

Adds a separate opt-in native run with the previously verified synthetic 0D heart/bed and nonlinear arterial/venous tubes. It checks 40 phases/beat, all 0D physical states (p, v, q, motion, ppc) and native cell area, flow and any previous-area history, and all eight phase-mean port flows. Tolerances are explicit in native units (0D 0.01 mmHg, 0.005 mL, 0.01 mL/s; 1D 1e-9 m² and 1e-9 m³/s; relative 1e-3). Two successive passes are required within 100 beats. Full-system save/load then repeats an entire subsequent beat exactly, compares both accepted trajectories, and exports phase CSVs for independent Python audit. This is a synthetic periodic orbit, not calibration or a real physiological waveform target. CI must establish whether the selected physical parameter set converges under these limits; do not assert success in advance.

## COUPLE-21: RK4 stage pressure waveform

Optional pinned 0D overlay adds `Network::step_pressure_linear` while retaining the original held-pressure API. All RK4 stage and accepted endpoint pressures use the actual linearly interpolated prescribed reservoir pressure; the returned stage-weighted flow remains the upstream `qmean`. The adapter selects this path when the opt-in CMake switch is enabled, otherwise rejects nonconstant RK4 waveforms. A forced linear RC exact solution checks temporal convergence and both integrated port and storage balances over four successive step halvings. Fourth order is expected only for the smooth isolated 0D RK4 integration, not the full 0D–1D macro coupling or the first-order 1D interior scheme. The original upstream repository is unchanged.

## COUPLE-22: waveform metrics infrastructure

Added a provenance-bound independent comparator and synthetic arithmetic/unit/failure tests. Published reference dataset DOI verified via the university catalog; the original archive was not retrieved, so the benchmark remains not reproduced. The source and procedure are documented in literature-validation.md. Actual reference waveforms, configuration mapping and mesh/time refinement are still required.

## Periodic endpoint regression correction

The native periodic jobs [49115268201](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49115268201) and [49115453094](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49115453094) failed in 0D pressure Newton at t=1.020000, while native single-beat and restart tests passed. Replaced accumulated macrostep addition with indexed subdivisions of each phase interval, keeping exact phase boundaries and allowing recoverable retries inside each subwindow. Added a no-sliver test covering the same phase/step schedule. Native multicycle qualification must still pass. The RK4 stage overlay independently passed the RC test with observed orders 4.151, 4.075, and 4.038 in run 49115453094; this is isolated smooth 0D accuracy, not full coupled order.

The first indexed-subwindow correction exposed a second issue in CI run 49116050188: per-phase ceil((target-start)/max_step) may select different counts at the same cardiac phase in different beats; the RC repeat-orbit assertion failed. The nominal count is now computed once from period/phases and max_step, independent of absolute time. Added an exact accepted-step count assertion to the long-clock regression. No tolerance or physical model was changed.

## Runtime and time-grid hardening

Native FSI build run 49116557311 failed before execution: the Ubuntu PETSc 3.19.6 headers lack MatGetState required by the pinned EONSim-new. The FSI CI now restores the upstream exact PETSc 3.23.7/MPI lock and compiles the real 0D numerical sources without unrelated YAML/JSON parsers in that environment. No native solver algebra has been changed. The core refuses async dispatch for thread-affine collective backends. Native periodic run 49116050188 completed the C++ multi-beat run but the independent next-beat audit rejected a scaled error 2.2579565 at d0_q_5 (phase .16 s); the mass ledger remained small. In addition to the fixed macro grid, the 0D adapter now snaps only clock-roundoff-sized substep-count ambiguity and tests an exact five-substep replay over 1600 macro windows. No acceptance tolerance is changed. Retain native evidence even on failure; obsolete in-progress CI runs may be cancelled when newer commits supersede them.
