# MONO-16e: expanded native 0D BE macro-window equations

Stacked on MONO-16c/d. The default native full-field initial layout
now exposes [node pressures, storage volumes, branch flows] at
every BE substep. Keep the original one-step nodal-only explicit
API available for direct callers. This is a fixed native substep grid
with the accepted initial history frozen; no native local step solve.

For each substep the original uneliminated pressure/storage law,
junction mass balance, reservoir pressure constraint, volume update,
and branch R/L momentum residual are assembled. The exact A action
includes previous-substep volume/flow couplings; B differentiates
endpoint pressure including the right-end ramp weight, C integrates
the supplied branch-flow unknowns and D is zero. Optional local PC
solves the block-lower-triangular internal time system chronologically
with bounded per-step dense factors, constructed only if called.
No all-window dense internal matrix is stored by this backend.

Global acceptance independently audits every intermediate native
eliminated pressure/momentum/storage equation, preserves actual
solved final p/v/q and integrates external supply. No Network::step
on acceptance. Current support: passive linear BE, up to 256 native
substeps and 200,000 local field unknowns; per-step dense PC width
<=512. Dense global reference has its own much smaller limit.
Unsupported active/RK4 physics, distributed full-field layout and
native 1D/FSI arbitrary-field equations remain separate work.

Tests compare time-coupled A/B/C directional actions to centered
residual differences, check the chronological inverse, and compare
multiple variable held/ramp windows against original native
condensed model states and exchange. CI pending.
