# MONO-16c/d: simultaneous full-field Newton, first backend

Introduce an opt-in FullFieldModel contract and FullFieldCoupler. Unlike
Coupler and TeamCoupler, the nonlinear unknown vector includes every
exposed internal field state plus shared junction pressures. Evaluate
F(x,p) and signed inward volumes V(x,p) at arbitrary trial fields with
accepted history frozen. The exact scaled operator is

    [ F_x    F_p E ]
    [ E^T V_x  E^T V_p E ]

with state/row scaling explicitly supplied by the backend and Pa/m^3
scaling on coupling rows. The exact operator does not invoke solve_A,
and allows an absent or singular internal inverse. The dense reference
is bounded. Optional PETSc COMM_SELF FGMRES uses exact full MatShell;
an optional bounded dense interface Schur block PC uses approximate
local solve_A actions **only as a preconditioner**, not as nonlinear
condensation. True full linear residual and nonlinear internal/junction
residuals are tested separately. Candidate states are committed only
after global convergence and independent accepted exchange checks.

Cardio0DAdapter provides the first actual native backend, restricted to
one smooth passive linear BE substep. The existing native residual and
four derivative blocks are reused; the globally solved nodal pressures
are retained. Reconstruct algebraically eliminated branch flows and
storage using the native BE formulas; no Network::step or local Newton
on acceptance. RK4, nonlinear/active valves, multi-substep windows and
unsupported native models fail closed. Native 1D and FSI arbitrary
field residual/commit contracts are not yet implemented; this is not
complete native 0D-1D-3D full-field qualification. No distributed global
physical-field vector, large-scale claim or release acceptance yet.

Tests include a coupled nonlinear storage fixture with independent
root checks, a singular internal block but nonsingular full system,
repeated ports, missing backend and rollback, PETSc full shell/PC
comparison, and native two-domain passive BE state/volume parity
against the existing condensed native path over multiple accepted
windows. CI pending.
