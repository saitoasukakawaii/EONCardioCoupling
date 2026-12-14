# MONO-15d: distributed outer block Schur PC

Optional explicit retained global junction set selects a PETSc FULL
Schur factorization over the complement (interior) and retained block.
Each domain leader contributes sparse approximate port entries to a
distributed AIJ preconditioning matrix P. Exact operator remains the
rank-local-action MatShell. No global exact matrix is assembled.
Repeated port aliases and off-owner entries add normally. Retained
index metadata is replicated; pressure and P rows remain distributed.

The outer FGMRES uses a PCSHELL calling a separate PREONLY P/P solve,
so PETSc never extracts a submatrix from the exact operator. The
interior inverse uses Jacobi and the approximate Schur is SELFP
(A11-A10 diag(A00)^-1 A01), with retained-block rank-local block
Jacobi/ILU. This is an approximate block Schur PC, not exact
elimination or a multilevel scalability claim. Existing Jacobi and
no-PC paths remain defaults. Require identical retained sets and
FGMRES, validate nonzero P diagonal, report actual PC applications
and local nonzeros, and check the original exact true residual.

The recovered full residual sums base exchanges separately from
linearized increments to avoid cancellation near equilibrium.
TeamNewtonOptions enables the Schur option on native leaders and
reports actual PC calls. The native restart fixture uses the retained
FSI junctions and compares against the same dense independent
reference. Synthetic nonsymmetric rings at 32 and 2048 junctions,
plus an empty-domain-rank case, intentionally use an approximate P
and require full solution accuracy and bounded sparse storage.
CI pending. Strong/weak scaling and larger native cases are separate.
