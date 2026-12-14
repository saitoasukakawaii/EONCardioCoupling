# MONO-16f: native fixed-grid arterial FV full-field backend

First 1D FullFieldModel backend: one arterial vessel with two pressure
ports, elastic or existing elastic-interface viscoelastic diffusion.
Choose an equal fixed substep grid from the accepted initial CFL limit
(.65 times adapter CFL fraction), capped at 256 substeps and 200,000
local unknowns. Every substep checks its actual cell and face CFL.
No adaptive schedule sensitivity is claimed; this is an explicit new
fixed-grid full-field mode, not identical to the adaptive condensed
adapter when there is more than one substep.

Unknowns are [A,Q] at EVERY substep. At an arbitrary candidate use
the same native MUSCL-Hancock/HLL/source/viscoelastic shadow algebra
on the candidate's predecessor, not a locally integrated trajectory.
Residual is x_k - Phi_h(x_{k-1},p_k), and inward volume is the sum of
native signed boundary flux quadrature. Directional actions propagate
only the requested predecessor and midpoint-pressure directions;
at superbee ties use a frozen selected-branch linearization instead
of calling the ordinary strict window-sensitivity receipt. Other
unsupported/switching branches fail closed. The ordinary adaptive
tangent path is unchanged. Optional chronological inverse uses the
identity diagonal and predecessor action; no inner Newton or
whole-window dense A is required.

Acceptance verifies every globally solved field against the actual
native explicit one-step update, including face/state/CFL receipts.
The native step is an independent audit and reconstructs auxiliary
reconstruction/history arrays, not an inner nonlinear solve. Install
the supplied solved A/Q, recompute velocity/wave speed/CFL and
storage, and commit on the candidate clone only. Compare integrated
volumes against the full residual before global commit. Capability
detection preserves the normal adapter path on upstream revisions
without the new optional overlay. The new mode does not yet cover
native venous/multi-vessel junction states or variable/adaptive clock
unknowns; they remain supported only by existing condensed paths.
CI pending.

Native CI adds off-solution centered A/B/C/D audits, chronological inverse, refused unconverged acceptance, and actual passive 0D/arterial 1D simultaneous windows (elastic and viscoelastic). Compare every intermediate A/Q and cumulative exchange with original native trialStep on the identical fixed grid, 0D accepted p/v/q against original native stepping, and verify the committed 1D fields are the actual globally solved fields. Checkpoint and conservation checks included.
