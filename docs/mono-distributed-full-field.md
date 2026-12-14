# MONO-16n/o/p/r — rank-local full-field linear solve and sparse Schur PC

The distributed full-field PETSc solver owns all internal DOFs on their
domain rank, with a single owner for each global pressure. Rank-block
layout [local x, owned p] uses O(ranks) offset metadata and a sparse
VecScatter to gather only required port pressures. Repeated pressure
aliases sum on the junction owner. The exact full scaled MatShell applies
A/B/C/D, never solve_A; an invertible full system with singular internal
A is allowed. True global scaled residual is recomputed after FGMRES.

Optional right block PC uses approximate local A inverse exclusively for
preconditioning, assembles the distributed sparse pressure Schur matrix
S_hat = sum E^T (D-C A_hat^-1 B) E with row/column scales, and applies
block back-substitution. Its pressure child uses rank-block Jacobi or
opt-in PETSc GAMG multilevel PC. GAMG is not assumed suitable for all
indefinite or nonsymmetric cardiovascular operators; no convergence
guarantee or performance claim. No dense global pressure matrix. Bound
PC assembly by local port count. No native cross-rank field callbacks.

Manufactured ring tests on 1/2 MPI ranks compare full and independently
reduced corrections with known exact state and pressure; include
concentrated ownership/empty domain ranks, singular A, inconsistent
options, sparse storage and pressure-slot bounds. CSV records problem
size, iteration and action counts, maximum rank wall time, true residual,
Schur storage and reduced timing. These are numerical linear benchmarks,
not actual native 0D–1D–3D qualification or scaling measurements on HPC.

The new API is a frozen distributed full-field LINEAR solve. It is not
a distributed nonlinear Newton driver or native MPI-team FSI bridge.
CI pending.
