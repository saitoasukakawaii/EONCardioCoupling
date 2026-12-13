# FSI-COUPLE-06/07 — reduced interface algebra and block Schur preconditioner

For a native domain residual F(x,p)=0 and signed port-volume function V(x,p), the exact local interface response is dV/dp = V_p - V_x F_x^{-1} F_p. The existing interface Newton already approximates this reduced response by local pressure perturbations (or analytic model callbacks). It is not a monolithic assembled global FSI Jacobian. The full reduced interface matrix is retained in GMRES.

Choose explicit retained pressure junction indices C (e.g., native FSI attachments or network separators), and interior indices I. The new preconditioner groups the induced interior graph deterministically into bounded connected blocks and factors each D_b = A_{I_b I_b} with scaled pivoted LU. It retains A_CC, A_CI and A_IC and forms S = A_CC - sum A_{C I_b} D_b^{-1} A_{I_b C}. Only inter-block interior edges are dropped in P, never in A. If no such edges exist the factor is exact for the reduced matrix. Retained dense factor size is explicitly limited (default 256, hard maximum 1024); interior blocks default 16, hard maximum 128. Singular factors fail with a diagnostic, no arbitrary shift or silent replacement.

The dependency-free sparse GMRES path applies P^{-1} on the left; the optional PETSc PCShell path applies it on the right, retaining the existing true residual audit. Both are on the replicated pressure interface; the PETSc solve remains PETSC_COMM_SELF. This is not a distributed full-field FSI block preconditioner.

Options:
```cpp
Options o;
o.linear_solver = LinearSolver::sparse_gmres;
o.sparse_preconditioner = SparsePreconditioner::interface_schur;
o.schur_retained_junctions = {1, 3, 5}; // actual global junction indices
o.schur_interior_block_size = 16;
```
For PETSc select LinearSolver::petsc_gmres and PetscPreconditioner::interface_schur instead (leave sparse_preconditioner at its default). Configuration is validated before any model trial.

Tests: nonsymmetric approximate P against an independently assembled dropped-edge matrix; full original-matrix GMRES comparison; exact P; pivoted LU, singular and invalid partitions; 32 junction + 31 storage reference chain, independently assembled and solved as an unreduced monolithic BE circuit by Gauss-Jordan elimination; dense/GMRES/Schur comparison of interface and internal storage pressure on nonuniform time steps; optional real PETSc comparison against dense, Jacobi and ILU. These are reduced-interface qualification tests, not a full native FSI monolithic calculation. Future native monolithic path must expose residual/tangent and port columns and retain the full ALE velocity/pressure/mesh/solid cross derivatives.

The branch is aligned to the accepted three-native-domain main e60a79b. The native ring executable now optionally uses actual PETSc PCShell with both FSI attachment junctions retained and one eliminated 0D–1D junction. A targeted native MPI test compares the new Schur-coupled trajectory against the full reduced dense interface solution on the identical accepted grid, requiring pressure agreement within 1e-6 Pa, port volume agreement within 1e-11 m3, nonzero PETSc linear iterations, and the existing raw ledger/restart checks. The locked Fortran/PETSc runtime is shared. No native FSI monolithic full-field tangent or large-network scalability claim.