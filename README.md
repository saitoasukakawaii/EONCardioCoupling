# EONCardioCoupling

Independent C++17 coupling library for cardiovascular 0D/1D/3D models. Version 0.2.0 is a **research prototype**, not a clinical tool. The upstream numerical kernels remain independent: this library coordinates interface variables, time advancement and conservation, rather than merging their source trees.

## Build and run

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
# single-configuration Linux/macOS builds:
./build/eon-coupled-tube > coupled_tube.csv
```

The standalone core has no third-party dependencies. CMake consumers use `EON::CardioCoupling` (via `add_subdirectory` or the installed `find_package(EONCardioCoupling CONFIG REQUIRED)` package).

## Integrate EONCardio0D

The optional adapter targets the upstream API at commit [`01d285332ca03dda19558f3aeb7b230e3ce13f57`](https://github.com/saitoasukakawaii/EONCardio0D/commit/01d285332ca03dda19558f3aeb7b230e3ce13f57). Install the upstream dependencies (Linux: `libyaml-cpp-dev`, `libjsoncpp-dev`, `pkg-config`), then:

```sh
git clone https://github.com/saitoasukakawaii/EONCardio0D.git ../EONCardio0D
git -C ../EONCardio0D checkout 01d285332ca03dda19558f3aeb7b230e3ce13f57
cmake -S . -B build-0d -DEON_CARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D" -DCMAKE_BUILD_TYPE=Release
cmake --build build-0d --target test_cardio0d_adapter test_cardio0d_closed_loop --config Release
ctest --test-dir build-0d -C Release -R coupling_cardio0d --output-on-failure
```

Link `EON::CardioCoupling0D` to use `Cardio0DAdapter`. It exposes prescribed-pressure nodes as ports, translates Pa to mmHg and mL to m³, preserves the upstream `State` across accepted steps, and integrates RK4 stage-mean flow or backward-Euler end-step flow. Only the standalone core is exported for installation in this release; the 0D adapter is a source-build target.

## Integrate native EONCardio1D

Use a separate checkout of the imported source at [2515d1f1](https://github.com/saitoasukakawaii/EONCardio1D/commit/2515d1f1d9487499c12ac8f14ae8bebbd9868ba6). The pinned overlay adds independent accepted-state cloning and persistent restart. Do not apply it to unrelated upstream revisions. Linux dependencies include Fortran, Eigen3, yaml-cpp, FFTW3 and pkg-config.

```sh
git clone https://github.com/saitoasukakawaii/EONCardio1D.git ../EONCardio1D
git -C ../EONCardio1D checkout 2515d1f1d9487499c12ac8f14ae8bebbd9868ba6
git -C ../EONCardio1D apply --check "$PWD/patches/cardio1d-state-2515d1f1.patch"
git -C ../EONCardio1D apply "$PWD/patches/cardio1d-state-2515d1f1.patch"
cmake -S . -B build-native -DEON_CARDIO1D_SOURCE_DIR="$PWD/../EONCardio1D" \
  -DEON_CARDIO0D_SOURCE_DIR="$PWD/../EONCardio0D" \
  -DEONCARDIO1D_ALLOW_FETCH_DEPS=OFF -DHREATS_NATIVE=OFF -DHREATS_STRICT_FP=ON \
  -DUSE_OpenMP=OFF -DUSE_TRANSPORT=OFF -DUSE_ADIOS2=OFF -DCMAKE_BUILD_TYPE=Release
cmake --build build-native --target test_cardio1d_adapter test_native_closed_loop --parallel
ctest --test-dir build-native -R 'coupling_cardio1d_adapter|coupling_native_closed_loop' --output-on-failure
```

The native C++20 adapter uses actual nonlinear finite-volume boundary fluxes, native CFL subcycling, sign conversion, pressure work and storage audits. Linear ramps use midpoint-sampled subwindows. Deep clone and same-build persistent restart are qualified for the tested elastic arteries/veins. The synthetic one-period 0D/1D closed loop passed with an independently audited volume ledger. This is not a whole-human physiological validation. Keep model-level parallelism disabled for native integrations until qualified.

Optional stage-resolved 0D RK4 ramps: apply `patches/cardio0d-rk4-pressure-01d28533.patch` to the exact pinned 0D checkout and set `-DEON_CARDIO0D_STAGE_WAVEFORM=ON`. Without the overlay, variable-pressure RK4 remains rejected. Optional PETSc interface solver: `-DEON_COUPLING_PETSC=ON`; the application owns PETSc initialization/finalization.

## Architecture

```
EONCardio0D  <-- adapter -->  EONCardioCoupling  <-- adapter -->  EONCardio1D
                                   |
                    optional EONSim FSI adapter
```

- Each domain implements `Model::clone`, `port_count`, and `advance`. A port receives a pressure waveform and returns signed time-integrated inward volume in SI. Held pressure is the default.
- Every exposed port belongs to exactly one massless junction. A junction may contain multiple ports from multiple domains.
- `Coupler` solves for junction pressures with Newton and backtracking. Each model supplies an analytic derivative, a trial derivative or local finite differences. `FullFieldCoupler` also solves for internal states. Both validate model clocks, port counts and volume balance before publishing the next state.
- A recoverable failure leaves the common clock, junction pressures, and owned model states unchanged. `step_with_retry` may halve the macro step; it returns one accepted step, not an entire time interval.
- The test models include a resistor, backward-Euler RCR and a first-order conservative linear acoustic 1D tube (not the production EONCardio1D solver).

See the [architecture review and benchmarks](docs/architecture-review.md), [interface contract](docs/contract.md), [validation](docs/validation.md) and [roadmap](docs/roadmap.md).

## Historical v0.1 baseline status and limitations

The core and example were compiled and executed locally on Linux with GCC 14.2 in Release. The 0D adapter is implemented against the inspected upstream API, but its linked test could not run in the offline local environment. The production EONCardio1D repository was empty at initial inspection, so no production 1D adapter is claimed. The CI workflow is supplied but remote CI has not run. No real patient geometry, nonlinear 1D solver, closed-loop physiological calibration, valve-network benchmarks, 3D coupling or clinical accuracy validation has been completed.

## v0.2.0 continuation

- `Options::waveform`: held (default, compatible with the 0D adapter) or linear pressure ramp. R/RCR have analytical ramp integration and interface derivatives. The linear tube evaluates the ramp at each CFL substep midpoint; its interior scheme remains first-order. Unsupported models reject linear mode explicitly.
- `Options::linear_solver`: dense (default) or sparse GMRES with diagonal preconditioning; model-local derivatives assemble only incident junction rows/columns. `parallel_models` opt-in independent concurrent model trials (callbacks must be thread safe).
- `step_adaptive`: transactional full versus two half-step comparison of interface pressures and integrated volumes; not a field-wide error estimator. Two half-step state is committed when accepted.
- `DomainAdapter` bridges generic backends with explicit native flux orientation, optional pressure-work diagnostics and a pressure traction helper. The separate [EONSim FSI integration](docs/eonsim-native-integration.md) requires a compatible native checkout and MPI.
- `save_checkpoint` / `load_checkpoint`: versioned model-specific reference states, strict configuration/topology checks, transactional restore. Production adapters without complete state serialization reject persistence. Checkpoints are text streams; callers should use temporary-file/rename for durable atomic publication.

```sh
./build/eon-closed-loop cases/closed_loop.case loop.chk > closed_loop.csv
python3 tools/verify_closed_loop.py closed_loop.csv
# To continue: change only duration_s in a copy of the case; retain the same model configuration.
./build/eon-closed-loop continued.case next.chk loop.chk > continued.csv
```

The closed-loop example uses a simplified periodic-elastance single pump, a linear arterial tube, compliant resistive bed and linear venous tube. It verifies coupling conservation and is not a calibrated closed-loop human circulation. See the current [acceptance matrix](docs/roadmap.md) and [v0.2 validation](docs/validation-v02.md).

## Current native qualification

See [COUPLE-16–25 qualification](docs/qualification-v03.md) for exact revision receipts and outstanding gates. The independent [waveform comparator](tools/compare_waveforms.py) checks declared phase, SI units, sign, SHA-256, and predeclared error tolerances; its synthetic unit tests are not literature validation. The original paper data must still be acquired and mapped without fitted phase/offset. See [literature protocol](docs/literature-validation.md).
