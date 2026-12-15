# VAL-10c4b6 — chamber pressure–volume data and work

Run `python3 validation/audit_chamber_work.py retained` on an extracted
native-complex-continuation-evidence directory. The command reads the
manifest, accepted endpoint states, continuation and energy receipts.
It verifies the source identity and input hashes before creating
`chamber-work/pressure-volume.csv` and `chamber-work/summary.json`.
The short diagnostic artifact uses `--short` and its own qualification
receipt. Use a fresh output directory. The extractor never advances a
solver. The whole-beat CI job can be retried from retained inputs.

Filter by trajectory (full or reduced) and chamber (LA, LV, RA or RV).
Plot volume_ml on the horizontal axis and pressure_mmhg on the vertical
axis, preserving row order. Time is in seconds. The initial record has
no preceding interval, so its flow and work columns are empty. Each
subsequent row contains the signed work of that single accepted window.
The exported path is open at the ends. A short interval is never labelled
as a complete cycle. The summary reports actual endpoint drift and the
difference between sampled maximum and minimum volume.

Positive work leaves the chamber. For volume change ΔV, the backward
Euler value is −P₁ ΔV. The independent flow expression is
P₁ Δt (Qout − Qin). With x = V − V₀ and stored energy U = E x² / 2,
the storage expression is (E₁ − E₀) x₀² / 2 − E₁ ΔV² / 2 − ΔU.
Each chamber must satisfy the registered pressure law, mass and energy
bounds. Activation input summed across chambers must match the upstream
network ledger. The separate trapezoid column uses −(P₀ + P₁) ΔV / 2.
It is a quadrature diagnostic and has no backward Euler acceptance role.

The scope is the registered synthetic seven-vessel graph with one
incoming and one outgoing branch per chamber. The output is intended
for numerical validation. It provides no clinical interpretation.
