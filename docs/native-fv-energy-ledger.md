# COUPLE-VAL-08e3b1: native FV flux/source energy ledger

Independent of the unmerged active-valve/full-beat series. The optional pinned
1D overlay adds trialStepWithFvLedger for exactly one uniform elastic vessel,
two pressure-controlled ports, one serial FV step. It captures the real Euler
scratch arrays immediately after the native solver and before workspace reuse:
face mass/momentum flux, cell RHS, friction predictor A/Q, old/new cell A/Q and
actual material constants. It rejects tapered geometry, viscoelasticity,
pressurization, terminal resistance and transport. Ordinary trials do not
allocate the receipt and retain the same path; receipts are returned only with
the explicit diagnostic trial, not included in persistent accepted history.
Both overlays must be applied in order; the new patch's hunk contexts were
checked against the pinned upstream files after applying the existing overlay.

A new targeted consumer couples two native BE RCR domains to a native artery,
then a native vein (4 cells each, 8 accepted held-pressure windows each). For
each converged coupling step a separate clone replays the *identical* native
FV step to retrieve the receipt; it must match the actual committed A/Q,
exchange and work. The first trial also checks rollback and that an ordinary
trial has no receipt. This is a distinct diagnostic fixture, not a rerun of
the existing long cardiac beat.

The independent Python audit checks signed port exchange, cell continuity,
shared interior face flux, actual momentum/mass RHS including the uniform
friction source Cf*Qpred/Apred, wall-law pressure and boundary momentum flux.
It reconstructs energy density H=rho*Q^2/(2*A)+integral(p(A)dA) and an exact
coordinate-increment discrete gradient (gA,gQ) such that

    H_new-H_old = gA*(A_new-A_old)+gQ*(Q_new-Q_old).

For each uniform cell the actual finite-volume update therefore gives

    dx*delta H = dt*g dot (F_left-F_right) + dt*dx*gQ*S_Q.

Sum the boundary contraction, interior contraction and source contraction,
rather than substituting static pressure work for total mechanical energy
transport. Report physical face pressure work plus kinetic transport, sampled
friction dissipation -rho*Cf*u_predictor^2*dt*dx, the flux/reconstruction
defect and source quadrature difference separately. The defect is an
algebraic remainder, not presumed positive physical or numerical dissipation.
This exact discrete accounting is not a proof of entropy stability, and
does not qualify tapered, junction, viscoelastic or complete-beat energy closure.

The dependency-free arithmetic test was run locally on the exact uploaded
fv_energy_math.py blob: 270 manufactured artery/vein cases; maximum energy
residual 5.42219207634e-18 J, area residual 5.59719516302e-21 m2, momentum
update residual 1.59811294345e-21 m3/s. All corrupted flux cases were rejected.
Actual native compilation, replay and CSV qualification remain pending CI.
The dedicated workflow runs only this new native case and independent audit;
the existing main CMake and ordinary regression tests are unchanged.
