# MONO-11a / MONO-13: native field action and time-map-consistent port tangent

Reuse the existing EONSim-new FsiStepAssembly::prepare_action and
action_phase kernels at the converged candidate stage. With the native
-fsi_matrix_free flag, an MPI PETSc MatShell refreshes only native
reduced ghost values, applies the exact element Jv and assembles
the output vector. KSP uses right-preconditioned GMRES, and the
assembled matrix is a preconditioner only (use -fsi_reduced_pc to
select the existing reduced element PC). The fixed assembled direct
MUMPS reference remains the default. Check the true residual using
the selected operator and report actual MatMult callback count.
The assembled PC still uses MUMPS and the reference size limit
remains; no scalable or completely assembly-free claim.

Extend the exact pressure column and signed inward volume row to
variable-step BDF2 and generalized-alpha. Accepted histories are fixed.
BDF2 uses the native effective time step; alpha uses stage pressure
weight alpha_f for a ramp and 1 for a held command, with flux integral
weight dt*gamma/alpha_m. Use the actual stage geometry and velocity
and native reduced slot weights, not the reconstructed endpoint.
A flat linear ramp is distinct from held pressure for differentiation.
BE startup remains BE. Native MPI command agreement now also includes
the optional start pressure presence. No arbitrary normal moving face,
svFSI alpha, fully coupled nonlinear field solve or scalable inner PC
is claimed.

CI adds two-step native BDF2, alpha ramp and matrix-free reduced-PC
two-port checks on 1/2 ranks. All compare independently perturbed
whole native trajectories; existing assembled BE and moving plane
tests remain. Qualification pending.

## Native matrix-free qualification failure and correction

Run [49130801307](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49130801307) built successfully and passed assembled BE, BDF2 and alpha one/two-rank derivative audits. Its matrix-free trial completed nonlinear field convergence then aborted in the port-response solve with PETSc SIGSEGV. Source comparison found the port MatShell did not mirror native Context::apply_direction's VEC_IGNORE_NEGATIVE_INDICES option, while FsiStepAssembly::action_phase deliberately inserts constrained negative row IDs. The corrected callback sets the option on every output, uses an owned PETSc ghost vector and explicit local-form copy, and drains vector assembly even when a local kernel fails. Root-cause hypothesis and fix await native regression; the previous signal is not declared resolved before CI.
