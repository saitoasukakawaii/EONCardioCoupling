# MONO-10a / MONO-12a — multi-window reference and moving BE port tangent

MONO-10a supplies a two-resolution centered finite-difference reference
of the actual native adaptive-window map. Every sample starts from an
independent committed clone and integrates the entire window, including
CFL subdivision, flux reconstruction, junction and boundary solves and
viscoelastic history where enabled. Each pressure column reports final
cell area, flow, previous area, inventory, signed integrated exchange
and pressure work derivatives, plus the change from halving the
perturbation. Changing the number of accepted native substeps is
rejected; equal count does NOT certify identical CFL times, limiter
branches or differentiability. It is not an analytic or algorithmic
tangent and does not change the production multistep FD fallback.
The adapter records ephemeral substep counts; checkpoints remain
unchanged. Total native ramp substeps now obey the configured cap.
Arterial/venous tests use non-rest history and held/ramp windows, check
state preservation, field derivatives, resolution consistency and
differentiated inventory balance. No viscoelastic fixture qualification yet.

MONO-12a extends the bounded native exact BE reference to fixed-normal
moving planes. On admissible variations the normal grid flow is zero.
For outward area vector a and mean fluid velocity u, the inward-volume
row is -dt (a dot du + da dot u), with the geometry variation mapped
through the native reduced trial slots including mesh trace weights.
The pressure load column uses the current area, and the exact physical
cell tangent already includes pressure traction geometry derivatives.
The previous accepted state is frozen. Standalone area derivative
tests use centered geometry differences and reversed node orientation.
The existing moving native fixture now compares full two-port
derivatives against separate centered native primal replays at two
steps and one/two MPI ranks; the independent Python audit is reused.
Existing fixed-face tests remain, and higher-order exact tangent
requests still fail closed.

Both changes await CI. Full native 1D algorithmic state sensitivity
(MONO-10), genuine native matrix-free FSI field action (MONO-11),
general moving surfaces/normal translation and higher-order ALE
tangents are NOT complete. The moving response here still uses the
bounded assembled MUMPS reference factor. No performance or clinical
validation claim. No upstream repository mutation.
