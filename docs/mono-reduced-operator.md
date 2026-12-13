# MONO-07: matrix-free reduced domain action

For a frozen domain Newton linearization, F + A dx + B dp = 0 and
V + C dx + D dp contributes to the junction balance. The new
`ReducedOperator` gathers pressure by E, computes a local solve
A z = -B E dp, and scatters D E dp + C z by E^T. Its right-hand side
is -sum E^T (V - C A^-1 F). The recovered internal correction is
-A^-1 F - A^-1 B E dp. Multiple ports at the same junction are
gathered repeatedly and scattered additively.

DomainActions represents A, its solve, B, C and D as callbacks,
without forcing an internal dense matrix or a globally assembled
junction matrix. The backend must freeze its candidate linearization
and manage factorization, state lifetime and MPI ownership. Every
internal solve is independently checked against the A action using
configurable residual tolerances in native row units. Full residual
reconstruction is separate from a Krylov residual; internal rows
retain native units and junction residuals are signed inward volume
in m^3. An inaccurate solve or malformed callback is rejected.

Tests compare every reduced column, nonzero-RHS recovery and full
residual against the existing explicit condensation oracle, including
repeated ports and stateless domains. A callback-only 2048-junction
ring verifies a separate stencil and linear action count. Negative
tests cover incorrect shapes, nonfinite input and an inaccurate solve.

This is a C++17 operator contract, not a PETSc MatShell integration,
native full-field FSI action, distributed interface ownership, inexact
Newton convergence guarantee or performance qualification. Existing
Coupler behavior is unchanged. CI qualification is pending at upload.
