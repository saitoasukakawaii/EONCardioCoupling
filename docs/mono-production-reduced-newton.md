# MONO-16b (first integration): production condensed Newton MatShell

Select `Options::linear_solver = LinearSolver::petsc_reduced`. Each
nonlinear evaluation still uses the existing transactional Coupler and
native model trials. Freeze the accepted-state or candidate receipt
port Jacobian (or the existing local finite difference fallback) once
per Newton iteration. Represent each already-condensed physical domain
as a stateless DomainActions port response and use the existing
ReducedOperator gather/apply/scatter inside PETSc MatShell. The global
exact sparse Jacobian is not assembled in this mode. The linear
operator, RHS and solution use SI integrated volumes and Pa; the
line search converts back to the existing pressure-scaled direction.

Jacobi mode assembles only the global diagonal, including contributions
from distinct local ports sharing the same junction. Interface Schur
mode assembles the port sparse matrix solely as PC input and uses the
existing bounded elimination. Assembled ILU is not supported with the
new mode. The existing sparse/dense and assembled PETSc paths are
unchanged. Inexact Newton's forcing residual is independently
recomputed through the exact shell; the original strict retry,
nonlinear line search, transactional checkpoint and acceptance tests
remain. Reports expose successful shell matvec/PC calls and peak PC
entry count, combined across adaptive step doubling.

Tests exercise repeated-port gather/scatter, 32-junction Jacobi and
Schur, FD fallback, inexact Newton and dense reference parity.
Native 0D–1D–3D tests use actual FSI candidate tangents, compare the
shell/Schur trajectory with dense all-FD reference, and independently
audit the one/two-rank exchange, restart and forcing receipts.

Scope: this is the production *condensed interface* Newton solve,
not simultaneous unreduced field Newton. The shell is COMM_SELF
replicated on native MPI ranks; the separate distributed interface
backend and native team orchestration are not connected here.
Local port Jacobians remain explicitly stored and native trial
derivative construction cost is not removed. No scaling claim or
full MONO-16 release acceptance. CI pending.

## Qualification correction

PETSc CI job [151290700919](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49180077153/job/151290700919) passed standalone MatShell and distributed tests but the production test failed the reconstructed junction residual criterion. The production call previously requested zero absolute tolerance on a physical-volume residual whose reconstruction sums opposing port exchanges. This can make the relative bound arbitrarily small near equilibrium. Use an absolute linear volume tolerance of at most 1% of h times the physical absolute flow tolerance, without changing nonlinear convergence thresholds or independent forcing verification. The hypothesis and correction need CI requalification; the previous failure is not declared resolved yet.

## Relative forcing correction

PETSc job [151293203179](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49180871285/job/151293203179) progressed beyond the previous recovered residual failure but rejected the strict forcing retry. Cap the physical absolute KSP tolerance in inexact mode by one tenth of the current requested relative tolerance times the true RHS norm. The independent forcing bound is unchanged. Reconstruct full junction residual by summing base volumes separately from linearized increments, retaining tiny increments that would be rounded away if added to each large opposing volume first. A cancellation regression checks the full equation with a 1e-8 increment against 1e12 base exchanges. CI requalification pending.
