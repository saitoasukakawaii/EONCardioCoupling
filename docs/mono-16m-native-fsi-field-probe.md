# MONO-16m/q: native FSI full-field reference and qualification boundary

The EONSim overlay is pinned to 04eaf9c7. The existing exact port response
is a condensed sensitivity at a converged native stage, not the full-field
residual required by the outer simultaneous Newton method.

This change adds a **read-only reference** to the same native FE stage:
`EonSimFsiAdapter::evaluate_fields` returns its independent reduced field
coordinates, native residual F(x,p), inward integrated port exchange V,
and dense exact A=dF/dx, B=dF/dp, C=dV/dx, D=dV/dp. Cell assembly uses the
native exact tangent and the same test/trial elimination, including FSI
interface aliases and frozen predecessor. B has the residual sign, not
the minus sign used in the native condensed sensitivity solve.

The scope is deliberately bounded: one MPI rank, <=2048 independent
DOFs, fixed ports, backward Euler, conformal elastic dual FSI with no RCR.
No inner SNES solve occurs, and the probe returns before native
acceptance/checkpoint publication. No moving-port, BDF2/alpha,
matrix-free MPI FSI, or external candidate commit is qualified here.
The read-only probe does not commit. The separate local acceptance
entry below is not yet a FullFieldModel bridge.

The adapter additionally checks input finiteness, the bounded candidate size,
accepted time/step, and the native receipt's clock, field identity, dimensions
and finite A/B/C/D entries. Regression cases exercise invalid commands and
read-only repeated probes from a committed restart generation. These checks
are preparation for a transactional external-candidate acceptance API; they
do not implement that API.

The opt-in `evaluate_field_actions` interface wraps a validated native
receipt in owned, frozen `DomainActions` and retains the candidate and
accepted clock. It deliberately constructs no local inverse or factor;
a singular internal block need not exclude a full-field exact action.
This is a dense single-rank reference, not a native sparse or matrix-free
FE implementation. Regression tests exercise A/B/C/D actions against
centered perturbations after an accepted restart generation and verify
that the full-field-only generic action helper supports singular A.

### MONO-17b: independent field and residual scales

The pinned native layout exports one field kind per independently owned
coordinate, based on its canonical `DofKey`: fluid velocity, fluid pressure,
interior ALE displacement, or solid velocity. An interface velocity alias
belongs to its solid representative, and the associated residual includes
the coupled momentum contributions. Eliminated ALE trace slots do not add
rows or columns. Unsupported entities and shape mismatches fail closed.

`NativeFsiFieldActions::scaled_initial` maps explicitly supplied positive
column/row reference magnitudes into `FullFieldInitial`. Velocity column
scales are in m/s, pressure in Pa, and ALE displacement in m. Row scales
must be in the native equation's integrated residual units: fluid
momentum, continuity, mesh extension (operator dependent), and solid/shared
momentum respectively. No universal numerical defaults are supplied.
Choose the scales once at the predictor and keep them unchanged during
Newton/line search. Scaling does not change the physical residual or
A/B/C/D; it is not a native convergence or acceptance criterion.
Tests use distinguishable artificial scales, reject invalid input and
verify native storage ordering on the initial and restarted stages.

### MONO-17c: native residual convergence gate

The optional final argument to `evaluate_fields` enables an independent
residual-only replay of both the accepted predictor and the candidate,
at the same fixed prescribed port pressures and frozen predecessor. The
overlay invokes EONSim's actual `FieldAcceptance` implementation with
the native layout and `SolverConfig`, including field-specific scales
and tolerances. Each field uses scaled RMS and the original native limit
`atol + rtol * initial_rms`. Fixed/aliased DOFs are eliminated, not
included as extra rows. The returned optional receipt has the native
field counts, norms, limits and a collective pass flag.

This check is a local final residual gate at the requested pressure,
not a changing merit function for the outer Newton iteration. Outer
scales from MONO-17b remain fixed through its line search. It does not
commit fields or authorize publication and does not replace the global
junction balance, native geometry/energy audits or checkpoint protocol.
The default probe performs no extra residual replay. Tests reject the
loaded predictor and recheck already-solved BE endpoints against old
history at initial and restart steps, independently audit RMS and
exchange parity, and check that both checkpoint descriptors are unchanged.

### MONO-17d: transactional external candidate acceptance

The explicit `EonSimFsiAdapter::accept_fields` entry requires a nonempty
native independent candidate, held port pressures, one MPI rank, fixed
ports and BE. The pinned native overlay reruns the MONO-17c residual-only
gate before skipping SNES, copies the supplied state without an inner
correction, and enters the existing native post-solve interface force,
geometry, endpoint reconstruction, exchange and history-commit path.
No dense A/B/C/D allocation or condensed port tangent is needed for
acceptance. The result identifies the external acceptance path.

The adapter uses an isolated candidate workspace, checks the normal
native exchange receipt, reopens the concrete checkpoint generation
and only then changes its accepted descriptor. Failed candidates leave
the prior accepted descriptor unchanged; isolated trial directories may
remain for diagnosis. This is a local transaction, not global
multi-domain publication: a future FullFieldModel bridge must invoke it
on a clone and publish all domains only after global acceptance.
No native distributed or moving-port acceptance is claimed. Tests compare
already-solved endpoint fields, exchange, pressure work and fluid volumes
against native condensed solves for two BE windows including a restart,
reject an unconverged predictor and stale/empty commands, and verify
independent generation ownership and restart.

### MONO-17e1: independent raw BE exchange ledger

The existing single-rank native tangent test additionally writes eight
raw accepted port receipts (two paths, two windows, two tags) from the
already executed native and external candidate paths. The standard-library
Python verifier independently recomputes signed BE transport, pressure
work, shared fluid inventory, restart clock/inventory continuity, and
per-port native/external parity. It rejects missing, duplicate and
nonfinite evidence and writes a SHA-256-bound JSON report. A synthetic
unit suite checks corrupted receipts, continuity and parity without
running another native solve. The inventory budget is the existing
synthetic fixed-port fixture budget (5e-7 m3 + 3% of net inward volume);
it is not a universal mass tolerance or clinical acceptance standard.
This is a port-work and secant-volume accounting audit; full energy,
kinematics and independent geometric reconstruction remain separate gates.

### MONO-17e2: independent Tet4 geometry and BE interface kinematics

The same executed fixture exports raw joined partition nodes, Tet4 cells,
boundary triangles and both accepted checkpoint field vectors. The Python
oracle reconstructs fluid and solid endpoint coordinates, signed tetrahedral
determinants, fluid inventory, fixed pressure-face outward area vectors and
P1 surface flux directly from these data. It audits the conformal shared
interface and BE wall displacement increments at both steps (zero initial
displacement in this specific fixture). Native checkpoint readers provide
raw data only; the Python audit invokes no solver, native geometry routine
or production quadrature. It binds the raw inputs with SHA-256 hashes.
This qualifies a fixed-port, conformal single-rank BE fixture only; neither
generalized-alpha/BDF2, arbitrary moving interfaces nor complete physical
energy balance is inferred. The extra evidence does not require another
native solve.

### MONO-17e3: independent discrete mechanical work balance

For this fixed-port BE fixture with a linear elastic solid, the same raw
checkpoint vectors and the explicitly exported material coefficients
reconstruct physical endpoint fluid/solid kinetic energy, elastic energy,
viscous and grad-div dissipation, BE velocity/strain increment terms,
ALE changing-volume inertia correction, relative advection work,
SUPG and PSPG work, and signed prescribed-pressure work. The pressure
test is the endpoint pressure, so the Galerkin pressure/divergence
terms cancel in the combined momentum/continuity work balance. Affine
P1 products are integrated by exact simplex mass moments. Stabilization
uses the original frozen predecessor-speed tau formula or explicit
constant tau. No residual, stress, energy, quadrature or geometry kernel
is called by the verifier.

The resulting identity is a discrete tested-equation work balance,
not a continuum energy inequality: ALE and stabilization terms can
have either sign. The report keeps their signs and never labels an
unexplained residual as numerical dissipation. The provisional fixture
acceptance budget is 1e-11 J + 1e-7 times the sum of absolute reconstructed
work terms. A separate parity check compares each term across native
and external candidate paths. The oracle rejects unsupported material
or loading policies; native CI must qualify the tolerance against
actual fixture outputs. No claim is made for nonlinear wall laws,
backflow, moving ports, BDF2/generalized-alpha or patient models.

### MONO-17f1: external accepted-generation failure recovery

The already accepted first BE window is reused as a fault fixture. A
private workspace receives independent copies of its manifest and rank
HDF5 file. Restore must reject trailing descriptor data, traversal,
missing rank data, malformed manifest, invalid HDF5 and a manifest/field
clock mismatch. After each rejection, the previously accepted descriptor,
clock, generation and original/copy file bytes must be unchanged; the
valid descriptor must still restore. No production generation is mutated.

A regular file at the fresh context's first candidate-directory name
exercises adapter workspace allocation failure, followed by a successful
read-only probe of the same accepted state. An isolated directory at
the native checkpoint publication target exercises failure of the actual
native current-pointer rename after rank data and manifest output. After
removing the obstacle, retry the checkpoint writer on the already
accepted fields and compare all field vectors and clock values exactly.
This tests the native publication layer, not an injected failure inside
the adapter's entire external acceptance operation. The CSV records
successful fault/recovery assertions. No extra native nonlinear solve
is needed. Cross-domain atomic acceptance, filesystem crash durability
and BE receipt-to-field authentication are separate remaining gates.

### MONO-17f2/17g1: opt-in full-field bridge and later-domain rollback

The separate `EonSimFsiFullFieldAdapter` implements the existing
`FullFieldModel` contract with explicit native scales, accepted-field
predictor, exact frozen A/B/C/D actions, clone-owned external acceptance,
and native checkpoint delegation. The original condensed adapter
remains unchanged. Only single-rank fixed-port held-pressure BE is
supported; condensed advance, ramps, local inverse/Schur preconditioning,
and adaptive endpoint error state are deliberately unavailable.

The native tangent regression reuses the already solved first-window
endpoint as a test-only predictor. A second, prescribed exchange domain
balances the actual FSI exchange but intentionally rejects acceptance
after the FSI clone has written a complete isolated generation.
The global coupler must keep its original time, pressures and serialized
accepted states byte-for-byte unchanged. A separate valid transaction
from the same predecessor must commit the supplied root with zero Newton
corrections. Isolated unreferenced candidate generations are retained,
not mistaken for global accepted state. This is a real native local
commit inside the generic global transaction, not a full nonlinear
0D-1D-3D root qualification. No extra condensed native nonlinear solve is
required; two acceptance replays and read-only native assembly are added.
The existing native test exports a two-row rollback receipt.

### MONO-17g2: unseeded simultaneous nonlinear Newton reference

The native two-port BE tangent fixture now also solves the actual
simultaneous internal FSI field and two junction pressures from the
native accepted-history predictor. Two independent algebraic
`HeldResistorField` test peers expose the exact held-pressure relation
`V=h(p-p_res)/R` with no internal unknowns. No solved endpoint is
injected into this Newton solve. The already executed condensed
FSI/resistor ring provides the independent numerical solution reference;
it is not rerun. The bounded dense full-field correction uses exact
A/B/C/D actions with no internal inverse or Schur PC.

The regression requires nonzero Newton/linear iterations, a nontrivial
field update, the strict native residual gate and exactly one isolated
native generation on global acceptance. It compares all independent
field coordinates and both pressures/port exchanges against the
condensed result, independently checks resistor inventory and actual
junction balance, and reloads the committed whole-coupler checkpoint
without advancing another window. The raw two-port CSV retains
iteration, residual, pressure and exchange evidence. Native CI must
qualify the specified fixture tolerances. This is a single-rank,
fixed-port, BE native FSI plus algebraic 0D boundary reference, not
native branching 1D/3D or distributed nonlinear qualification.

### MONO-17h1: native three-domain simultaneous Newton reference

A new single-rank closed-ring mode connects actual Cardio0D passive BE,
Cardio1D finite-volume and native FSI full-field adapters. Two short
windows (0.5 and 0.4 ms) require a common one-substep native FV grid in
both full and condensed paths; these are new reference windows, not a
repeat of the existing four-window adaptive-subcycling qualification.
The condensed reference advances once per new window. The full-field
Newton starts at the accepted predictor, uses exact simultaneous
actions without an inner inverse/Schur PC, and commits a single FSI
generation only after global convergence. Field and interface comparisons
use declared fixture budgets. FSI row reference scales are tightened
relative to its native residual scale; the original native gate still
reassembles and checks the candidate at acceptance.

The test checks actual port volumes, signed work, domain inventory,
junction balance and all independent endpoint field coordinates,
including a nontrivial FSI update. It restores the whole-coupler
checkpoint after the first accepted window without solving it again,
then continues on the second. A standalone Python oracle reads raw
three-domain receipts and independently recomputes balance, work and
continuity, preserving an evidence hash. This is a bounded single-rank
linear-wall fixed-port held-pressure BE reference. Native CI must
qualify all tolerances and the actual nonlinear path; no distributed
nonlinear or physiological validation is claimed.

### MONO-17h2a: frozen three-domain FGMRES reference preconditioner

A separate explicit reference-inverse option on the bounded native FSI
full-field bridge supplies `solve_A` from the same immutable dense
linearization. Factorization is lazy and shared across copies of the
action receipt; exact A/B/C/D products and default no-inverse behavior
are unchanged. Singular A fails only when its optional inverse is
requested. The generic dense condensed helper remains eager. A hard
2048-row bound prevents use of this helper as a general large sparse PC.

The controlled native ring additionally constructs one actual frozen
initial three-domain operator and compares PETSc right-preconditioned
FGMRES against the dense correction on the identical operator, using
the existing Schur PC and local 0D/1D inverse actions. Both must pass
the independently recomputed scaled true linear residual; the test
requires real PC applications, correction agreement and unchanged
accepted checkpoint state. It writes a raw linear receipt without
another native nonlinear advance. Synthetic core tests cover singular
lazy-factor failure isolation, valid solves, copied actions and wrong
RHS shape. This qualifies only the bounded serial frozen-reference
path after CI passes. It is not a scalable FE block inverse, a
distributed nonlinear solver, or a FGMRES nonlinear trajectory test.

### MONO-17h2b: restarted FGMRES nonlinear continuation and linear ledger

The follow-up reference fixture uses one dense first window and one
right-preconditioned PETSc FGMRES second window, after restoring the
complete accepted three-domain checkpoint. Both use the same explicit
lazy native inverse policy; dense exact action does not request it.
The second window has no dense fallback. No additional nonlinear
trajectory or condensed reference solve is introduced. Existing
field, pressure, volume, pressure-work and single-generation gates
remain unchanged.

FullFieldReport now pairs each successful Newton correction's scaled
RHS norm with the true linear residual norm. Accepted adaptive reports
preserve coarse/first-half/second-half ordering for both vectors.
A new per-correction CSV and independent Python gate check contiguous
iteration coverage, fixed fixture tolerances, recomputed residual limits,
solver selection and actual PC/matvec counts against the accepted-window
receipt. This is an audit of reported true-residual norms, not an
independent reconstruction of the full Jacobian. The original frozen
linear dense-vs-FGMRES correction test remains as the independent
linear comparison. Native and core CI must qualify the new trajectory;
this does not establish scalable sparse or MPI-distributed FSI.

### MONO-17h3a: direct native sparse tangent receipt

An opt-in read-only probe assembles the native independent A block
directly into sorted sparse row accumulators and canonical zero-free CSR,
using the same exact local element tangent and eliminated row/column
weights as the dense reference. No dense n-by-n A allocation occurs on
that path. B/C/D retain their bounded port-block representation.
The adapter validates offsets, ordered unique column indices, shape and
finite coefficients and exposes an immutable CSR A product. The default
dense probe, convergence replay, and accepted-state paths are unchanged.
The CSR helper deliberately provides no local inverse yet.

The existing single-rank fixture compares every sparse coefficient
(including structural zeros), residual, exchange and port block to the
same dense candidate at a perturbed initial field and a restarted
predictor; it also checks CSR directional action and unchanged accepted
descriptor. Core synthetic tests reject malformed and nonfinite CSR and
verify singular/empty rows remain legal for exact full-field action.
No additional native nonlinear solve is required. The original native
2048-row reference limit and fixed-port BE scope remain; this is not
yet a PETSc sparse inverse, field-split PC, or distributed sparse matrix.
CI qualification is required before enabling it in the nonlinear bridge.

### MONO-17h3b: native CSR/PETSc AIJ local sparse inverse

The new opt-in sparse LU policy creates a sequential PETSc AIJ matrix
directly from the same immutable canonical CSR used by exact A actions.
Preallocation uses the per-row nonzero count. A lazy, shared KSPPREONLY
and PCLU/MUMPS factor is initialized on the first inverse request only;
all later RHS reuse it, and failed setup does not publish a factor.
The helper checks input shape, finite values, KSP convergence and an
independently computed CSR true residual with 1e-12 absolute plus
1e-9 relative tolerance. MUMPS is required explicitly (no dense or
alternative solver fallback). PETSc ownership remains on the caller
thread and all receipts must be destroyed before PetscFinalize.

The native off-root initial and restarted reference probes compare
direction and pressure-column RHS against the existing dense A factor,
check zero RHS and repeated/copied action receipts, and retain raw
sparse inverse evidence. The FullFieldModel bridge exposes explicit
dense-exact, dense-reference-LU, sparse-exact and sparse-PETSc-LU
policies. It preserves the policy through clone and uses CSR even in
the sparse predictor. The controlled three-domain FGMRES path now
uses CSR/AIJ local inverse instead of the dense A inverse; the first
global dense reference correction still assembles the full global
matrix from exact actions. No extra nonlinear trajectory is added.
The same 2048-row reference bound remains. This is a single-rank
sparse direct reference PC, not yet native four-field approximate
FieldSplit/GAMG or a distributed solver. CI qualification is required.

### MONO-17h3c: native four-field index sets and opt-in nested FieldSplit

The read-only native probe independently checks semantic field membership
against the native owned row sets before returning. The coupling header
builds sorted disjoint velocity, pressure, ALE mesh displacement and
solid velocity index sets, with full coverage and explicit empty-field
rejection for the PC. Interface aliases are classified only once by
their native independent representatives.

A separate sparse-native-FieldSplit policy reuses EONSim's existing
`configure_schur_solver` on the directly assembled serial AIJ A block.
It uses the native multiplicative flow/mesh/structure split, nested
velocity/pressure FULL Schur with SELFP, and native default GAMG child
PCs. Local FGMRES solves to a strict original-CSR residual gate, with
a distinct `eon_coupling_fsi_local_` PETSc prefix and no automatic
MUMPS/dense fallback. The PC is lazy; exact actions never request it.
The established sparse LU trajectory remains the default reference.

The existing initial and restarted sparse probes compare the optional
local FieldSplit inverse on the same direction/pressure-column/zero
RHS against the already built dense factor; evidence records all four
row counts, nonzeros and true residual/correction parity. No additional
native nonlinear solve or duplicated reference trajectory is required.
Core tests cover malformed field partitions. This is a bounded serial
reference and native PC reuse; the actual iterative convergence and
GAMG behavior require CI, and no MPI or large-scale performance claim
is made.

### MONO-17h3d: independent raw sparse inverse reconstruction

Export the actual canonical CSR coefficients, independent physical field
labels and two pressure load columns, plus the original RHS and all
three solution vectors (dense reference, sparse LU and native FieldSplit)
for each already executed initial/restarted probe. The independent
standard-library Python oracle reconstructs the directional, pressure
column and zero RHS commands; computes original-matrix true residuals
and reference correction differences; checks the four field counts,
canonical sparse structure, and all eight required RHS cases for both
inverse methods. It compares the raw reconstructions to the original
summary receipts and hashes all five inputs. No PETSc, native assembly,
additional RHS solve or nonlinear trajectory is invoked by the audit.
Synthetic tests include corrupt coefficients, fields, vectors, limits,
and missing or duplicate rows. Actual native CI remains required before
enabling the FieldSplit nonlinear trajectory.

### MONO-17h3e1: sparse inverse lifecycle and work receipts

Each opt-in sparse inverse receipt now exposes owner-thread diagnostic
snapshots, shared with its copied solve callback. Snapshots report
successful setup and RHS counts, last/cumulative PETSc iterations,
steady-clock setup and cumulative solve durations (including the
original CSR residual gate), and raw CSR/dense payload bytes. Reading
statistics or applying exact actions must not initialize the factor.
Each initial/restarted probe checks exactly one setup per solver, five
LU calls (including the existing repeated RHS) and four FieldSplit
calls, and verifies malformed RHS rejection does not increment those
counts. A separate CSV records the actual work per call. No additional
RHS or nonlinear solve is introduced. Payload bytes exclude PETSc,
factor, allocator, and process memory; timings are observational only
and do not establish a performance speedup. Native integration CI
must qualify the instrumentation before further trajectory changes.

A companion independent Python profile gate validates the complete call
schedule, one-time setup, cumulative iteration arithmetic, invariant
setup duration, nondecreasing solve duration, raw matrix dimensions
and payload arithmetic, and original-CSR residual receipts. It checks
both solver summaries and hashes the inputs. The profile has no
minimum-speed or timing-ratio gate. The synthetic self-tests reject
corrupted counters, bytes, durations, residuals and incomplete traces.

### MONO-17h3f: continuous sparse FieldSplit nonlinear restart

Extend the controlled ring by one new 0.35 ms window, following the
existing 0.5 and 0.4 ms windows. The first window applies exact CSR
actions with no local inverse and dense global Newton correction. The
second restores the accepted state with sparse LU and uses global
FGMRES; the third restores again with native nested FieldSplit and
uses global FGMRES. The selected local operator policy is checked
before the step, after clone-owned acceptance and after restore.
The same physical checkpoint round-trips exactly across policy
changes; no PC factor is persisted or implicitly substituted.

The existing condensed reference trajectory advances once per each
of the three windows, with no separate trajectory replay or relaxed
acceptance tolerances. The linear receipt records the local inverse
policy independently of the outer method. The two audits now require
all three windows, the original physical-field and conservation gates,
a nonzero iterative-PC application count, and the original scaled
true-residual gate. Synthetic corruption tests reject missing third
windows and incorrectly reported local inverse policy. This is a new
serial qualification gate, not an already validated result, nor a
claim of distributed scalability or relative performance.

The existing single-rank BE tangent test now checks off-root centered
directional A/C, independent pressure perturbations B/D, and no
checkpoint publication. This does NOT constitute the 0D-1D-3D full-field
coupled acceptance (MONO-16q).

Remaining gates:
- qualify the external commit path and independently audit kinematic,
  energy and mass ledgers, including rejection and restart edge cases;
- expose a reusable stage/session lifetime and rank-local exact actions with team collectives and
  a coordinated nonlinear line search/rejection protocol;
- qualify simultaneous nonlinear Newton with native 0D/1D/FSI FullFieldModel and compare accepted
  physical fields, port volumes, inventories, clocks and restart with
  independent native condensed references;
- qualify BE first, then BDF2/generalized-alpha, moving ALE ports and
  multi-rank teams, before measuring actual native full/reduced timings.
