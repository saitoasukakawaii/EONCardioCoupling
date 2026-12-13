# MONO-10c: first native arterial full-window tangent

Opt-in `Cardio1DAdapter(network, cfl, max_substeps, true)` enables
held-pressure native multi-substep differentiation for a single elastic
artery with two external pressure ports. The native overlay carries a
forward directional shadow of the strict non-transport arterial
MUSCL-Hancock reconstruction, superbee limiter, HLL flux, friction and
geometry source, characteristic pressure boundary and finite-volume
Euler update. Pressure columns propagate the entire cell area/flow
direction and accumulated outward volume through the actual native
CFL schedule, including the active maximum-speed derivative and the
remaining-time branch. The adapter converts the native outward volume
Jacobian to the existing inward candidate receipt. The primal solver
is unchanged; after each step the shadow is compared to its actual
reconstructed fields, final state and characteristic outflow. A
nonsmooth or unsupported branch, or a primal mismatch, discards the
whole tangent and retains the existing FD fallback. No last-step-only
approximation is used. Tangent configuration is algorithmic, not
physical checkpoint identity; clones preserve the opt-in but retire
receipts. Linear ramps, veins, viscoelasticity, native internal junctions,
and alternative HLL algebra builds are not yet supported by the new
multi-step path. No full native performance claim.

Native CI adds a smooth two-cell non-rest held-pressure artery with
multiple CFL substeps and an interior HLL face, compares all state and
volume derivative columns to whole native centered replays, tests
candidate receipt signs, rollback and clone isolation, and exercises
unsupported vein fallback. Existing native tests still run. Qualification
pending at upload; the full MONO-10 scope is not complete.
