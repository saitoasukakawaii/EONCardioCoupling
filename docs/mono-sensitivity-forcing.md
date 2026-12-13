# MONO-10b foundation / 12b geometry / 14a / 16a

Substep sensitivity propagates a frozen local FV step through state,
sampled pressure and duration Jacobian actions. The extended state may
contain clock and history. The recurrence differentiates both the next
state and cumulative exchange, using the old state in both equations.
A separate nonlinear map tests nonzero initial sensitivity, state-dependent
duration, stage pressure and clock. This is a reusable chain rule, not
yet native FV kernel/limiter differentiation. Production 1D fallback
remains unchanged. The full-window reference merged in PR #12 is the
future native acceptance oracle.

ALE exact directional derivatives cover arbitrary nondegenerate triangle
motion, including old/new coordinates, spatial velocity, normal grid
velocity, time increment, relative BE exchange and straight-trajectory
swept volume. The orientation branch is fixed. This standalone geometry
derivative does not authorize arbitrary normal moving native pressure
faces, whose current contract remains fixed-normal.

Opt-in outer interface inexact Newton derives a bounded forcing term from
successive accepted nonlinear RHS norms. Iterative solve tolerance is
chosen conservatively relative to the existing solver's residual guard.
Every returned direction is independently checked against the true
unpreconditioned forcing bound. A failed relaxed solve retries once at
the configured strict tolerance; no silent acceptance if that fails.
Line search, physical acceptance and rollback remain unchanged.
Reports carry target/achieved residuals and retries; step doubling
concatenates the three executed successful paths. This adapts the outer
linear solve only; variable inner FSI operator and a nested inexact
Newton convergence theorem are not claimed.

Native ring CI adds a separate exact-port-tangent / inexact PETSc Schur
mode, compared against a dense all-FD trajectory and audited for
restart, volume and work on one/two ranks. No clinical acceptance or
large-scale speedup claim. CI pending.
