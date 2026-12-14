# MONO-11b: native block-preconditioned exact FSI response

Opt-in runtime config fsi.external_tangent_block_pc requires the existing
external_exact_port_tangent and native -fsi_matrix_free flags. The exact
operator remains the frozen native Jv MatShell. The preconditioning matrix
is the existing assembled full or reduced native element tangent.
A separate PREONLY KSP owns EONSim-new's existing configure_schur_solver
on that matrix: multiplicative flow/mesh/structure split, velocity/pressure
FULL Schur with SELFP approximation, and GAMG subsolvers (with a scalar
Jacobi rigid block if applicable). The outer PCSHELL invokes this child,
rather than extracting fields from MatShell. FGMRES is used because coarse
solves can be inexact/variable. The prefix external_tangent_pc_ isolates
child PETSc options from the nonlinear primal solver. No outer global
MUMPS factorization in this opt-in branch; direct reference remains default.

All port columns still use independently recomputed true unpreconditioned
residual bounds. Candidate-only action/PC call counts and iterations are
checked across MPI ranks and cleared by clone/restart. The BE two-port
test compares independently perturbed native trajectories on one and two
ranks and against the assembled reference. The existing size bound
(20000 DOFs, 32 ports) remains; this is a first native block-PC
integration, not validated large-scale performance. CI pending.
