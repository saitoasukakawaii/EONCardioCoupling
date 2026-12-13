# MONO-10d: venous and viscoelastic single-vessel held-window tangent

Stacked on MONO-10c. The opt-in single-vessel shadow now covers venous
pressure reconstruction, inverse collapsible wall law, Hancock predictor,
two-sided HLL min/max waves, geometry equilibrium source, venous wave
speed/CFL derivative and pressure characteristics. The characteristic
integral differentiates its actual fixed-panel Gauss-Legendre quadrature;
the implicit area derivative uses the converged pressure-law inversion.
Switching quadrature panels, tied active nonsmooth slopes and invalid
local states abandon the receipt rather than supply arbitrary derivatives.

For optional native viscoelasticity the explicit FV update is followed
by forward differentiation of the native Crank-Nicolson tridiagonal
diffusion solve. The substep derivative propagates both coefficient
and right-hand side dependence on the adaptive duration. Native
dataToOld copies previous cell area before each FV step; this history
direction is verified and exposed in the candidate-only receipt.
The native solver's elastic-interface opt-in remains mandatory.
The authoritative primal, checkpoint schema and normal FD fallback
are unchanged. The opt-in constructor bool now covers the supported
single-vessel arterial/venous paths.

CI adds independent two-resolution centered whole-native replay tests
for elastic and viscoelastic arteries and veins (two-cell interior
face, non-rest, held pressure, multi-CFL window), plus a nonsmooth
resting venous fallback and checkpoint isolation. Native network
junctions, full ramp differentiation and alternate HLL algebra remain
outside this stage. Qualification pending; no acceptance claim.
