# MONO-10e: local native internal-junction implicit tangent

Builds on the native ramp branch. At the actual native internal
junction's audited numerical flux states, eliminate the local
characteristics and resistance-adjusted total-head equations using one
scalar common-head Schur response. Return dA/dw, dq/dw and dH/dw,
where w is the outgoing characteristic on each vessel, and all q point
out of vessels into the junction. Reconstruct the full differentiated
mass/characteristic/head residual independently for every column.
Near-sonic, invalid and inconsistent tangents are rejected.

The candidate-only native StepResult records the **last substep's**
junction receipts, explicitly identifying each vessel/end and node.
This is a local implicit response, not a full network macro-window
tangent. Failure of the optional linearization clears the local receipt
without altering the authoritative native primal. Full network volume
Jacobian remains unavailable until the native FV shadow propagates
these junction directions across every vessel and substep.

Tests compare 2-, 3- and 4-face responses with independently solved
nonlinear constant-wave-speed junction equations, including nonzero
resistance and flow, and inspect the actual native bifurcation receipt,
face signs and rollback. CI pending. Native merge/trifurcation and
resistance fixtures and multi-vessel macro propagation remain required.
