# VAL-10c4b1 — every-window 0D energy and held-pressure coupling work

Add actual endpoint state evidence to the pending matched-grid continuation
(PR #89), not a second native run. The initial and every accepted full and
reduced endpoint include complete native 0D p/v/q and FV A/Q arrays, native
1D volume and other external supply. The same accepted-window clock and
signed port ledger bind these data to the existing continuation receipt.
The original periodic calculation (#87) and its recorded numerical policy
are untouched. Failed/incomplete trajectories are retained and do not pass.

For each 0D storage element in SI, let x=Vold-Vref, y=Vnew-Vref and
E0/E1 be its old/new elastance in Pa/m3. The independent BE accounting is

    dU = (E1*y*y - E0*x*x)/2
    activation = (E1-E0)*x*x/2
    BE_loss = E1*(y-x)^2/2
    dU - activation + BE_loss = Pnew*(Vnew-Vold)

For resistance/ideal valve branches, reconstruct loss h*R*Qnew^2
and separately check h*(Pfrom-Pto)*Qnew. For each domain verify the
lumped balance dU - activation + BE_loss + R_loss - Wport = 0,
with Wport = sum(Pport * actual inward volume). Verify nodal and
reservoir signed volume balances independently, including junction
nodes. Audit native FV pressure work against the actual signed port
exchange, common junction pressure and per-interface L1 work mismatch.
Check telescoping 0D storage energy against actual initial/final states.

The fixed gates reuse the earlier independent BE cardiac beat audit:
2e-9 J per-domain per-window energy residual, 2e-7 J cumulative
0D residual, 5e-10 J storage/branch identities, 5e-11 J per-window
interface work, 2e-8 J per-interface L1 work, 2e-12 J native pressure
work, 2e-15 m3 node/port mass. Explicit new telescoping and endpoint
volume linkage gates are 2e-8 J and 2e-15 m3. Record each domain's
signed energy totals, interface L1 work and separate native FV pressure
work. The prior full/reduced phase, substep, restart and transport gates
must also pass. No threshold is relaxed. Run 24 analytic BE fixtures
and 48 branch/volume corruption checks, and reject six changed actual
state archives even when their member hashes are updated.

This is not complete FV discrete energy accounting. FV A/Q endpoints
are preserved for subsequent work, but actual face mass/momentum fluxes,
friction source quadrature, kinetic transport, reconstruction defects,
and accepted-versus-diagnostic-replay corrections must still be obtained
from a compatible instrumented native FV path. Internal junction energy
and the corrected GUI compiler policy remain separate qualifications.
The original seed and same native source pins must be accepted before
new numerical execution. Native compile, controls and actual energy
receipts are pending; code upload alone is not an energy pass.

## VAL-10c4b2b — seven-vessel accepted storage

For each full and reduced endpoint, integrate kinetic energy density
rho Q²/(2A) and the wall pressure primitive from reference area to A
over the 29 cells. The reference pressure contributes Pd (A - A0).
Use the registered arterial square-root and venous 10 and −3/2 power
laws with Poisson ratio 0.5. Check each change against the independent
coordinate-increment gradient and each vessel total against its endpoints.
The transport check |Q| dt <= A dx is a necessary advection bound only.
The two additional damaged archives alter area and finite flow after
the first window.

The vessel_storage section gives separate kinetic and wall changes,
total 0D plus 1D stored energy change, signed 1D storage minus inward
pressure work and the sum of absolute per-domain, per-window differences.
The latter retains differences hidden by cancellation. Both differences
still include kinetic transport, friction and numerical effects. Neither
is a dissipation estimate or a closed FV balance. No solver rerun is
needed to process retained continuation files.
