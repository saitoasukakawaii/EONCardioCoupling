# MONO-10h: venous and mixed-material network window tangent

Extend the already accepted multi-vessel arterial tangent to venous
and mixed-material junctions. At a frozen audited native root let
s=A*dI/dA be the actual characteristic quadrature slope and c^2/A the
physical pressure-law slope divided by density. With outward q, u=q/A,
r=R/rho, w=q/A+I(A) and H=(P-Rq)/rho+u^2/2, elimination gives

    a=(c^2-u*s)/A+r*(s-u)
    b=u-r*A
    k=(s-u)/a
    g=(c^2-u^2)/a
    dA=(dH-b*dw)/a
    dq=g*dw-k*dH
    dH=sum(g*dw)/sum(k)

For s=c this reduces to the accepted arterial head Schur response.
Use the actual venous fixed-panel quadrature derivative at the boundary
and retain the existing directional invariant derivative on reconstructed
interior faces. Reject panel-switch/near-singular/nonfinite slopes and
inconsistent differential equations; the authoritative primal proceeds
with its existing FD fallback. No native root solver is replaced.

Tests add independent nonlinear 2/3/4-face examples with intentionally
distinct characteristic and pressure-law slopes, and asymmetric actual
three-vessel native venous and mixed/resistive bifurcation cases for
held and ramp commands. Check cross-port volume/work response, all
cell and history fields, volume derivative conservation, primal
checkpoint parity, and fallback contract. The mixed case is a synthetic
common-baseline numerical fixture, not a physiological artery-to-vein
model. CI pending; no native merge/trifurcation or large-network
scalability acceptance claim.
