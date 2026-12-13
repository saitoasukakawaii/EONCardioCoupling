# Initial verification record

## Executed locally

Environment: Linux, GCC 14.2.0, CMake. Release and Debug with AddressSanitizer/UndefinedBehaviorSanitizer were built and executed. Both CTest targets passed in each configuration. The standalone library was installed to a temporary prefix; an independent CMake consumer successfully configured with `find_package(EONCardioCoupling CONFIG REQUIRED)`, linked `EON::CardioCoupling`, and executed.

Core verification groups:

1. Three-resistor analytic pressure and inward/outward sign at a three-way junction.
2. Backward-Euler RCR analytical state and independent storage/reservoir balance.
3. CFL=1 characteristic propagation, arrival at `L/c`, impedance and proximal/distal signs.
4. Two-junction source–tube–RCR coupling with 1D subcycling, discrete storage conservation and global inventory.
5. Complete rollback when a trial model fails, deterministic retry, and rejection of malformed output as a programming error.
6. Nonlinear cubic port law with iterative residual convergence.
7. First-order temporal convergence for a coupled resistor–RCR against its independent continuous-time exponential solution (20/40/80 steps).
8. Duplicate and unconnected topology rejection.

The example produced 200 samples over 0.2 s. The CSV is retained at `validation/coupled_tube.csv`. The maximum absolute total inventory residual reported by the example was approximately 1.32942e-12 mL (the tube and RCR storage changes are computed from their states, separately from external volume ledgers). This is a discrete conservation result for a synthetic case, not proof of physiological accuracy or spatial convergence.

## Not executed

- `coupling_cardio0d_adapter`: production upstream library linkage was unavailable locally (offline container; upstream dependencies not installed). Source and linked BE/RK4 test are supplied for pinned upstream CI.
- Remote CI: repository write access was unavailable; cross-platform status is unverified.
- Production EONCardio1D: repository was empty at inspection. No production solver validation is claimed.
- Physiological closed-loop validation, full nonlinear 1D characteristics, real clinical datasets, 3D/FSI coupling and literature reproduction: not performed.
