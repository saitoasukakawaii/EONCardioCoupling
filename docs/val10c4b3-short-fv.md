# VAL-10c4b3 — short coupled energy reconciliation

The optional CMake target test_complex_fv uses the same graph loader,
state recorder and solver tolerances as the retained continuation. Its
isolated CI job applies the pinned diagnostic overlays, including the
junction overlay from PR #90. The ordinary continuation still uses only
the state overlay. Neither job modifies production defaults.

After 100 reduced preparation steps, copy one common state into both
solvers. Over eight matched windows, observe every 1D network on a
committed clone with the actual accepted pressures. Roll back each clone
and check checkpoint identity. Preserve predictor values, both face
fluxes, RHS, native boundary stars, accepted states and interface work.

The Python audit uses SI units and inward-positive exchange. For each
vessel the change in accepted storage equals pressure work plus kinetic
transport minus sampled friction and flux reconstruction defect, plus
source quadrature difference and the acceptance correction, up to the
discrete contraction residual. The defect is the difference between
physical boundary energy transport and the contraction of numerical face
fluxes. It has no prescribed sign. Keep the internal junction's signed
total-head power and use external kinetic transport only in the coupled
balance. Opposing 0D and 1D pressure work remains visible in its residual.
The audit checks BE and FV balances, telescoping, native port work,
positive losses and six damaged inputs. A short pass cannot qualify
whole-beat convergence, retained restart, entropy stability or clinical use.
