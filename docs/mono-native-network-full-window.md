# MONO-16j/k/l — native network fixed-grid full-field FV

Generalize the full-field window to all native vessel cells: [all A, all Q]
in stable native vessel order, repeated per fixed substep, and arbitrary
native pressure-port count (bounded at 64). The qualified single arterial
tube retains its existing fast shadow. For a network or venous vessel,
install the arbitrary predecessor on a private native clone, evaluate
one explicit FV step, record actual native internal-junction roots and
their implicit tangent receipts, and differentiate the predictor,
characteristic roots, flux and diffusion on that predecessor. The
authoritative primal remains the native one-step FV update. No converged
whole macro-window advance or local nonlinear time-window solve is used.

The junction action propagates each incoming characteristic direction
through the audited common-head/mass-conserving root, including actual
venous quadrature slope and resistance. Internal junction unknowns are
locally eliminated algebraic face roots (not separate global unknowns).
The full Newton unknown vector retains every cell A/Q on every substep.
Unsupported/switching root/flux branches fail closed. Existing native
junction degree, material and elastic-interface-viscoelastic limitations
remain. A full-field native CFL schedule is fixed per Newton window.

Acceptance independently replays one native step per accepted substep,
checks every supplied physical cell, preserves native reconstruction
and previousArea, and commits the globally supplied fields. Port exchange
and total storage are independently audited.

Tests use actual asymmetric arterial, venous and mixed/resistive
viscoelastic bifurcations, fixed-grid original-step parity, off-solution
directional checks, chronological inverse and unchanged accepted history.
No native FSI, adaptive-clock sensitivity, arbitrary junction-law or
large-network performance claim. CI pending; exact original patch hunk
contexts verified against the pinned upstream commit.
