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
cmake --build build-0d --target test_cardio0d_adapter --config Release
ctest --test-dir build-0d -C Release -R coupling_cardio0d_adapter --output-on-failure
```

Link `EON::CardioCoupling0D` to use `Cardio0DAdapter`. It exposes prescribed-pressure nodes as ports, translates Pa to mmHg and mL to m³, preserves the upstream `State` across accepted steps, and integrates RK4 stage-mean flow or backward-Euler end-step flow. Only the standalone core is exported for installation in this release; the 0D adapter is a source-build target.

## Architecture

```
EONCardio0D  <-- adapter -->  EONCardioCoupling  <-- adapter -->  EONCardio1D
                                   |
                         future 3D CFD/FSI adapter
```

- Each domain implements `Model::clone`, `port_count`, and `advance`. A port receives a held static pressure and returns signed time-integrated inward volume in SI.
- Every exposed port belongs to exactly one massless junction. A junction may contain multiple ports from multiple domains.
- The driver solves simultaneous pressure unknowns with scaled finite-difference Newton and backtracking. Repeated trials start from identical committed states. No trial commits until all junctions meet the flow residual tolerance.
- A recoverable failure leaves the common clock, junction pressures, and owned model states unchanged. `step_with_retry` may halve the macro step; it returns one accepted step, not an entire time interval.
- The test models include a resistor, backward-Euler RCR and a first-order conservative linear acoustic 1D tube (not the production EONCardio1D solver).

See [interface contract and mathematics](docs/contract.md), [validation](docs/validation.md) and [roadmap](docs/roadmap.md).

## v0.1 baseline status and limitations

The core and example were compiled and executed locally on Linux with GCC 14.2 in Release. The 0D adapter is implemented against the inspected upstream API, but its linked test could not run in the offline local environment. The production EONCardio1D repository was empty at initial inspection, so no production 1D adapter is claimed. The CI workflow is supplied but remote CI has not run. No real patient geometry, nonlinear 1D solver, closed-loop physiological calibration, valve-network benchmarks, 3D coupling or clinical accuracy validation has been completed.

## v0.2.0 continuation

- `Options::waveform`: held (default, compatible with the 0D adapter) or linear pressure ramp. R/RCR have analytical ramp integration and interface derivatives. The linear tube evaluates the ramp at each CFL substep midpoint; its interior scheme remains first-order. Unsupported models reject linear mode explicitly.
- `Options::linear_solver`: dense (default) or sparse GMRES with diagonal preconditioning; model-local derivatives assemble only incident junction rows/columns. `parallel_models` opt-in independent concurrent model trials (callbacks must be thread safe).
- `step_adaptive`: transactional full versus two half-step comparison of interface pressures and integrated volumes; not a field-wide error estimator. Two half-step state is committed when accepted.
- `DomainAdapter`: generic backend with explicit native flux orientation, optional pressure-work diagnostics and pressure traction helper. Production EONCardio1D/EONSim-new integration is not claimed.
- `save_checkpoint` / `load_checkpoint`: versioned model-specific reference states, strict configuration/topology checks, transactional restore. Production adapters without complete state serialization reject persistence. Checkpoints are text streams; callers should use temporary-file/rename for durable atomic publication.

```sh
./build/eon-closed-loop cases/closed_loop.case loop.chk > closed_loop.csv
python3 tools/verify_closed_loop.py closed_loop.csv
# To continue: change only duration_s in a copy of the case; retain the same model configuration.
./build/eon-closed-loop continued.case next.chk loop.chk > continued.csv
```

The closed-loop example uses a simplified periodic-elastance single pump, a linear arterial tube, compliant resistive bed and linear venous tube. It verifies coupling conservation and is not a calibrated closed-loop human circulation. See the current [acceptance matrix](docs/roadmap.md) and [v0.2 validation](docs/validation-v02.md).
