# MONO-08/09: PETSc matrix-free reduced interface

Build with EON_COUPLING_PETSC=ON, initialize PETSc in the caller, and use
solve_reduced_petsc(ReducedOperator, ReducedPetscOptions). The exact
operator is a PETSc MatShell applying the MONO-07 frozen Schur action
S v, never an assembled global S. The solve uses right preconditioning
and the unpreconditioned norm. It recovers internal corrections and
independently recomputes both the reduced residual and the recovered
full junction balance against max(atol, rtol*norm(rhs)). Full internal
row residuals are returned in backend units for independent auditing;
individual internal solves are checked by MONO-07.

Options provide GMRES/FGMRES, no PC, explicit approximate sparse
Jacobi, or the existing bounded graph block interface Schur PC.
Approximate coefficients are caller supplied in m^3/Pa. No basis
probing, silent fallback, or approximation of the exact shell action.
The block PC factors the supplied approximation once, drops only
cross-eliminated-block entries of that approximation, and reports
block count and dropped entries. FGMRES additionally accepts a custom
possibly variable inverse callback; ordinary GMRES rejects this mode.
The physical operator must remain frozen and linear for both methods.
This is not a license to vary the internal operator or claim inexact
Newton convergence. Callback exceptions stay on the C++ side of the
PETSc C boundary; the first error is preserved.

The interface remains PETSC_COMM_SELF, owner-thread/replicated.
Collective native callbacks require coordinated invocation, not independent
rank progress; distributed interface ownership is not provided. No
native FSI response, full-field solve, or timing claim is made here.
Existing assembled Coupler path remains unchanged. Non-PETSc builds
retain a public fail-closed stub. Counts include only KSP MatMult/PC
callbacks, not the final verification and recovery actions.

The PETSc CI target now includes a 32-junction nonsymmetric ring with
nonzero internal residuals: compare every recovered correction against
explicit dense condensation; check true residuals; exact Schur PC
should converge in one iteration; deliberately approximate PC still
solves the exact shell system; FGMRES exercises a variable callback.
Reject missing Jacobi diagonal, custom PC under GMRES, callback failure,
and exercise zero RHS. Core CI tests the no-PETSc stub. Qualification
pending at publication.
