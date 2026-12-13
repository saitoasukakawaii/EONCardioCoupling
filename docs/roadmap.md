# COUPLE-01–15: implementation and acceptance matrix (v0.2.0)

| ID | Scope | Local acceptance | Remaining dependency |
|---|---|---|---|
| 01 | Independent C++17 core and package | Pass; Linux/Windows/macOS CI passed | — |
| 02 | SI pressure/volume, multiport topology | Pass | Native boundary mapping |
| 03 | Transactional clone/rollback and clock | Pass | Native solver snapshots |
| 04 | Strong Newton and local block Jacobian | Pass | Native Jacobian verification |
| 05 | Retry and interface step doubling | Pass | Internal-state error control |
| 06 | Resistor, RCR, linear tube reference | Pass | Nonlinear 1D validation |
| 07 | EONCardio0D BE/RK4 adapter | Linked BE/RK4 tests passed in GitHub CI | Additional native 1D/3D integration |
| 08 | CMake install, CI | Local install; Linux/Windows/macOS and pinned 0D CI pass | Native 1D dependency provisioning |
| 09 | Native 1D source adapter, clone patch, signs and CFL substeps | Source syntax check, patch dry run and upstream 4/4 port-only tests pass; full nonlinear runtime pending | Full upstream checkout, dependencies and runtime clone/artery/vein tests |
| 10 | Closed-loop pump–arterial tube–bed–venous tube | 3000-step reference test; independent ledger pass; pinned native 0D biventricular/linear tube BE/RK4 linked tests pass | Calibrated biventricular 0D plus actual native nonlinear arterial/venous networks |
| 11 | Linear waveform, analytic local derivatives, adaptive interface estimate | R/RC analytic and FD tests pass; tube first order | Native higher-order stage-compatible waveforms, AD, field error estimates |
| 12 | Independent benchmark and literature registry | Analytic RC and CSV audit pass | Published waveform data reproduction |
| 13 | Sparse local assembly, GMRES, parallel model trial | 24-junction dense/sparse/FD comparison pass | PETSc/distributed scalability and large native models |
| 14 | Generic CFD/FSI backend, outward normal traction and native volume/work sign | Mock pass | Real EONSim-new ALE/FSI adapter, total stress, work/energy acceptance |
| 15 | Versioned reference checkpoint and case runner | Bitwise resumed RC trajectory, schema checks | Native field checkpoints, generalized topology config and atomic filesystem writer |

No native model or external literature case is accepted based only on source, mocks, or analytical reference models. Reuse validated results when unchanged; rerun affected numerical paths. External backends must supply their actual integration rules and clone all mutable state.
