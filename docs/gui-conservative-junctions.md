# Explicitly selecting and verifying conservative internal junctions

The compiler now writes `solver.couplingConservativeJunctions: true` in every
actual 1D domain. The frozen EONCardio1D source already implements this option;
this change does not upgrade that source or modify a numerical kernel.

## Behavior and compatibility

At EONCardio1D `df4f7c765270efc3cefe40e0a614ce08832d5869`,
`CoupledNetwork.cpp` reads this flag with a default of `false`. Its ordinary
`trialImpl` first evaluates the original junction solve, then calls
`refineInternalNodes` when the flag is true, and finally audits the actual
junction faces. The refinement keeps the outgoing characteristics and original
total-head law. It corrects the mixed-unit legacy Newton solve using common-head
admittances and an explicit mass equation. A flux sum already within
`1e-18 + 1e-12 * sum(abs(Q))` m³/s needs no correction. Invalid or nonconvergent
states still fail; no residual or CFL threshold is relaxed.

The old graph compiler omitted the flag. Its graphs therefore used the legacy
default even though the registered Boileau B2/B3/B4 configurations explicitly
enable the conservative correction. This patch makes that numerical policy
explicit for serial and bifurcating internal 1D junctions. The omitted-switch
path is not assumed to violate every graph's conservation budget. A single vessel has
no internal junction to refine. Geometry, wall laws, terminal models, coupling
controls, graph version 2 and manifest version 1 remain as specified by the
input graph.

`Network1D` import now accepts this solver field and requires an explicit
boolean `true`. A missing value, `false`, `null`, a number or a string fails
with a migration message. This prevents the compiler from silently replacing
an imported native network's legacy junction policy. The bundled imported-tree
example is migrated. Users of other saved native-tree graphs must review the
policy, set `config.solver.couplingConservativeJunctions` to `true`, and rerun the
graph. Ordinary vessel graphs require no schema migration; their newly compiled
manifest deliberately adopts the conservative correction.

The GUI frontend must mirror this import contract. Its native bridge records
the SHA-256 of the compiler, runner and Python executable together with the
compiled manifest digest. The compiler digest changes even for an unchanged
source graph. The existing runtime-identity checks reject an old baseline when
starting a new study or continuing a study with a different compiler. Historical
raw results retain their original identities; they are not evidence for the
corrected manifest. Packaged compiler hashes, source locks and candidate checks
must be refreshed when the companion GUI adopts this compiler revision.

## Short native regression

Run the compiler tests and the real native bifurcation regression:

```sh
python3 -B tests/test_multiscale_graph.py
python3 tests/test_multiscale_gui_conservative.py build/eon-multiscale conservative-junction-output
```

The second command uses the existing three-vessel bifurcation/RCR graph for
0.004 s with 0.0004 s reporting windows. It runs the corrected manifest and an
otherwise identical counterfactual with the switch omitted. It reconstructs
each sampled 1D inventory from all cell areas times their native cell lengths,
and subtracts the signed raw external port exchanges. It checks cell identities,
coordinates, finite fields, complete clock coverage, manifest port identities,
ledger agreement and successful completion. The corrected path must meet a
1e-18 m³ maximum window imbalance and a 1e-17 m³ cumulative imbalance. The legacy
counterfactual is reported against the same budget without requiring it to fail.
Four evidence-only mutation controls alter a sampled area, a signed flow
magnitude, a flow sign or the conservative configuration flag; the independent
checker must reject each mutation. The existing whole-network GUI audit also
runs unchanged on the conservative result.

The existing native GUI workflow builds against the same frozen 0D and 1D
sources, runs this short comparison and retains both manifests, native CSVs,
stdout/stderr, actual checkout pins, build flags, binary SHA-256 and a receipt
with hashes for every raw file. Source inputs are checked against the frozen
upstream pins and the native build's CMake cache. This is a targeted junction-policy
regression. It does not rerun or replace a registered literature campaign.

### Local verification before PR CI

The actual short native run used the Coupling native sources at
`b08821f5dcd270dd839c3667f5e938215d103c65` with the modified compiler and the
frozen upstream 0D/1D pins listed below. Its binary SHA-256 was
`273647f274045b6cf3ab64c4f48e8fab0ef161af4c8a52bc14b9c13658537209`;
the compiler SHA-256 was
`c8b45afa26b33e67530d105018d3a2a49604ba833b504c512ca9b8752470e757`.
Both runs accepted 10 windows through 0.004 s:

| Native policy | Maximum reconstructed window imbalance (m³) | Signed cumulative imbalance (m³) | Same fixed budget |
| --- | ---: | ---: | --- |
| Explicit conservative correction | 1.309530307248012e-21 | 3.268810985656427e-21 | Pass |
| Original omitted switch | 2.0558064520387594e-19 | 3.4714774735622787e-19 | Pass |

The four mutation controls were all rejected. Eleven compiler tests and the
existing native dense/GMRES comparison passed. The local toolchain was GCC and
GNU Fortran 14.2.0, CMake 4.5.1, Python 3.12.16, Eigen 3.4.0, yaml-cpp 0.8.0,
FFTW 3.3.10 and JsonCpp 1.9.6,
with Release, strict 1D floating point, CPU-specific optimization disabled and
OpenMP disabled. Dependencies were unpacked into a separate build prefix.

The initial idea of requiring the legacy path to fail the window budget was
disproved by these data. A separate 0.02 s diagnostic with the original graph
and one with 2/3.5 mm branch radii and 0.5/0.9 MPa branch stiffnesses also left
both policies within the unchanged budget. These diagnostics did not change
the acceptance thresholds or the production graph. The test uses corrupted
evidence as its negative controls and reports the legacy comparison honestly.
Exact PR and packaged-candidate CI remains a separate acceptance gate.

## Relationship to accepted literature evidence

These are the actual executed source revisions from the original artifacts,
not merely the workflow head commits:

| Scope | EONCardioCoupling | Coupled EONCardio0D | EONCardio1D |
| --- | --- | --- | --- |
| Frozen GUI before this compiler change | `037dcd3105e715445d6b9128f54950d2eefe4f8d` | `01d285332ca03dda19558f3aeb7b230e3ce13f57` | `df4f7c765270efc3cefe40e0a614ce08832d5869` |
| Original B2/B4 run 49273332580 | `57e40987920b4c5d1d72b3e8d2e228f7e59cd229` | `01d285332ca03dda19558f3aeb7b230e3ce13f57` | `bdcadfe75d8cf5201c5008143ec2ad5d664f0e71` |
| B3 recovery run 49299538071 | `782fa74e82a5ea5017e73433bf410400f62a01cc` | `01d285332ca03dda19558f3aeb7b230e3ce13f57` | `bdcadfe75d8cf5201c5008143ec2ad5d664f0e71` |

The B3 recovery and frozen GUI have identical `src`, `include`, `apps` and
graph-compiler source contents in EONCardioCoupling. The B3 validation target is
separate. Compared with original B2/B4, the frozen GUI includes the prescribed
BE pressure-DOF seed correction and additional substep diagnostics. B3 recovery
and the corresponding micro-pressure regressions qualify that correction;
original B2/B4 receipts keep their original source identity.

The literature 1D pin is a descendant of the frozen GUI pin. The intervening
changes add local-time APIs, optional flux integration arguments and optional
active-node masks. The ordinary synchronous `trialStep`/`trialWindow` path keeps
the same equations when those options are unused. Source continuity is useful
component evidence; it is not equality of the two compiled binaries.

Even with the junction flag aligned, the drivers differ. The literature driver
uses a prescribed-flow inlet and one native `trialStep` per registered macro
window. The GUI supplies pressure commands through `Cardio1DAdapter` and uses
`trialWindow` with CFL subcycling. The registered B4 vessels also explicitly use
balanced reconstruction; ordinary `Vessel1D` graph modules do not imply that
setting. Accepted B2/B3/B4 evidence therefore supports the stated native
components and numerical mechanisms, not an exact GUI reproduction, arbitrary
network validation, local-time qualification or clinical use.

Source and run records:

- [Frozen 1D CoupledNetwork.cpp](https://github.com/saitoasukakawaii/EONCardio1D/blob/df4f7c765270efc3cefe40e0a614ce08832d5869/CoupledNetwork.cpp)
- [1D source comparison](https://github.com/saitoasukakawaii/EONCardio1D/compare/df4f7c765270efc3cefe40e0a614ce08832d5869...bdcadfe75d8cf5201c5008143ec2ad5d664f0e71)
- [Original B2/B4 campaign](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273332580)
- [B3 recovery campaign](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49299538071)
