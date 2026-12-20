# Coupling architecture review

The review compares the integration paths at `c223b89` with the revised code. The main correctness risk was disagreement between coordinators about which candidate could become the next accepted state. The changes keep C++17 for the core, preserve both version 1 checkpoint formats and leave upstream kernels, numerical overlays and tolerances intact.

## Ownership and execution

```text
.eon graph -> multiscale_graph.py -> manifest -> eon-multiscale -> Coupler

Library entry points for models, junctions, accepted clock and pressures
              |
   +----------+-------------------+------------------------+
   |                              |                        |
 Coupler                     FullFieldCoupler          TeamCoupler
   |                              |                        |
 WindowTrials                internal equations        native MPI teams
   |                              |                        |
 local volume Jacobians      full-field actions        leader interface
   |                              |                        |
 dense / GMRES / PETSc        dense / PETSc             PETSc
   |                              |                        |
 check candidate and ledger  check accepted exchanges  collective decision
```

- [State ownership](../src/coupling_state.cpp) is shared by the two in-process coordinators. Each exposed port has exactly one junction. Multiple ports of one model can contribute to the same junction. A full-field clone must still implement `FullFieldModel`.
- [WindowTrials](../src/coupling_trials.cpp) reads an immutable start state. Trial models own their candidate state. The local derivative order is committed analytic, candidate analytic, then finite differences. A held perturbation moves both endpoints. A ramp perturbation moves only the end.
- [WindowSolver](../src/coupling.cpp) assembles and solves for pressure. The dense path writes directly into dense storage. Sparse GMRES and assembled PETSc use sparse rows. The reduced PETSc shell retains physical volume derivatives and builds only the requested preconditioner entries.
- [FullFieldOperator](../src/full_field.cpp) applies the simultaneous state and pressure system. The exact product works with singular internal blocks. The optional block preconditioner has its own inverse requirements.
- [TeamCoupler](../src/team_coupler.cpp) owns a distributed transaction. The distributed [reduced](../src/distributed_reduced.cpp) and [full-field](../src/distributed_full_field.cpp) operators solve linear systems. Callers still own the nonlinear acceptance decision and PETSc lifecycle.

## Findings and regression coverage

| Priority | Failure at the baseline | Change and regression |
|---|---|---|
| High | A bad map on one MPI rank could raise a configuration error locally and a retryable failure elsewhere. A retry could leave peers waiting in a collective. | [One severity vote](../src/mpi_phase.hpp) per existing stage. Fatal failures outrank configuration errors, which outrank numerical failures. [Reduced](../tests/test_distributed_reduced.cpp), [full-field](../tests/test_distributed_full_field.cpp) and [team](../tests/test_team_coupler.cpp) tests inject single-rank faults. |
| High | A model could change its port count, return the old number of volumes, and enter the accepted topology. An initially balanced full-field window could skip invalid solver controls. | Validate clocks and port counts around trial operations and restore. Check solver options before the first convergence decision. [Window](../tests/test_window_transactions.cpp) and [full-field](../tests/test_full_field.cpp) regressions check rollback. |
| High | Summation in model order could pass while the reported junction volume in endpoint order exceeded tolerance. A retryable failure could also mask a contract error in the same async batch. | Audit published volumes in endpoint order for ordinary and adaptive windows. Consume concurrent results in model order with priority for contract failures. Tests exercise cancellation, simultaneous failures and second-half rollback. |
| Medium | The pressure-only reader depended on caller locale and accepted unquoted tokens. Cloning rebuilt the topology before a checkpoint header and endpoints were fully checked. | Parse the header and ordered topology first, require quoted names and payloads, validate clones and publish only after checking the end of the stream. Preserve the distinct `EONCOUPLE` and `EONFULLFIELD` tags. |
| Medium | Native 0D advancement could silently interpret a malformed held waveform as the endpoint pressure. A tree import could divide by zero before heart-rate validation. Output budgeting omitted the initial sample. | [0D waveform tests](../tests/test_cardio0d_adapter.cpp) cover the primal, tangent and field paths. [Graph tests](../tests/test_multiscale_graph.py) cover derived time scales, chamber timing, phase limits and the initial and final samples. |
| Medium | Distributed headers include `mpi.h` while CMake linked MPI privately. Three standalone helpers were absent from the install tree. | Export the MPI dependency only in PETSc builds. [External consumer](../tests/installed) builds through `find_package` with just `EON::CardioCoupling`, including the CSR, FSI partition and storage headers. |

## Reproducing the pinned native runtime

The [first three-domain run](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/50570697956) stopped before compilation when the standalone micromamba download failed the pinned SHA-256 check. Both native workflows now apply the [environment-only patch](../patches/eonsim-restore-04eaf9c7.patch) alongside the external-window overlay on EONSim-new `04eaf9c7`. This backports only `scripts/cloud/restore.sh` from [EONSim-new d9318053](https://github.com/saitoasukakawaii/EONSim-new/commit/d93180531a5bfbf67a5b3b1bc3c6ee877808dd41). The script verifies the conda-forge archive before extraction and verifies the executable against the original digest before use. The PETSc 3.23.7 lock and MPI ABI remain fixed.

## Measurements and reproduction

**Adaptive windows.** For two balanced probes with no Newton correction, step doubling needs one trial per model for the coarse step and each of two half steps. The old implementation cloned two whole networks as well, giving ten clones. The [counter regression](../tests/test_window_transactions.cpp) observes six. Coarse models are released before the first half step. The accepted state always comes from the second half step.

**Full-field product.** The old product constructed a scaled copy of the full input and all physical domain slices. The new product reuses one call-local slice and keeps the scaled pressure vector. Scratch storage is independent across concurrent calls.

| MSVC 19.35 x64 Release, per product | Baseline | Revised | Reduction |
|---|---:|---:|---:|
| Bytes requested through scalar operator new | 10,493,430 | 6,360,358 | 39.39% |
| Allocation calls | 206 | 164 | 20.39% |

The [probe](../tools/benchmark_full_field.cpp) uses 32 synthetic domains of 8,192 states each and one shared junction. Four rounds of 40 products checked all 262,145 output values per product. Counts include callbacks and the returned vector. Peak resident memory, native backend cost and end-to-end solver speed require separate measurements.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
cmake --install build --config Release --prefix "$PWD/package"
cmake -S tests/installed -B consumer -DCMAKE_PREFIX_PATH="$PWD/package" -DCMAKE_BUILD_TYPE=Release
cmake --build consumer --config Release
ctest --test-dir consumer -C Release --output-on-failure
# Single-configuration GCC or Clang build
c++ -std=c++17 -O2 -Iinclude tools/benchmark_full_field.cpp build/libeoncardiocoupling.a -pthread -o build/benchmark_full_field
./build/benchmark_full_field
```

For the measured build, run from a Visual Studio x64 developer shell after the Release build.

```bat
cl /nologo /std:c++17 /EHsc /O2 /MD /Iinclude tools\benchmark_full_field.cpp build\Release\eoncardiocoupling.lib /Fo:build\benchmark_full_field.obj /Fe:build\benchmark_full_field.exe
build\benchmark_full_field.exe
```

The MSVC closed-loop and linear impedance-reflection CSVs matched the baseline byte for byte. All eight supplied multiscale examples retained the same compiled manifests. These checks cover software behavior on the specified cases. They establish no new physiological qualification.

## Remaining risks and next experiments

1. The [1D field adapter](../src/cardio1d_adapter.cpp) evaluates the same differentiated window separately for the internal and port outputs. Measure the four action calls per product on a native network. A combined action should be compared with all four independent blocks, including zero-state domains and repeated junction indices, before changing the public action interface.
2. The [FSI workspace](../src/eonsim_fsi_adapter.cpp) creates a new generation for every trial. A long-lived workspace can accumulate trial directories and increase restart discovery cost. Inventory live checkpoint references and exercise restart across generations before introducing reclamation.
3. Graph validation protects the compiler path. A hand-edited manifest goes directly to the C++ runner. Cross-check both readers with the same malformed fixtures before treating externally supplied manifests as equivalent to compiled input.
4. A severity vote can synchronize failures only after all participants reach it. Native callbacks that perform collectives must still execute matching communication in their communicator. Test each native MPI overlay with the pinned dependencies before enabling model-level concurrency.
