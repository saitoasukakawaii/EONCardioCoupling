# Independent archived native beat energy receipt (VAL-08e3a independent review)

This is an independently implemented archive-only verification of the pinned
synthetic ideal-valve, held-pressure backward-Euler 0D / FV 1D case. It imports
neither production solvers nor their auditors. No new native calculation or
solver tolerance change was made. This supplements PR #62; it does not assert
that its skipped archive audit step ran, or replace its general verifier.

## Source binding and reproducibility

- Source run: [49240267164](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49240267164), PR #60, head `241bcd2d056a3c1acdaaa3077e340c8e324b509e`, successful continuous native beat workflow (actual CTest, independent PV audit and artifact publication executed).
- Artifact ID: `16731821789`, continuous-native-beat-evidence, ZIP SHA-256 `e113fcd75e5ae2859e96da1bd0ae8fa81562922c184ab8848594c751029ebca5` (matched downloaded bytes).
- Raw CSV SHA-256: `e5e1a26f6de08b6aa3ebd973adf82f73123e5e0db534070ea7152948e1e7906e`. Original passing JSON binds this digest.
- Independent verifier Git blob: `e6c4de7cffe8631c7332426feb2c9fd49cbd3d51`; SHA-256 `7f780ccad607ebc05b95cd3ecc567af8968ca03690d76b64d5fdfaec25becc06`.
- The audit result below is from local execution on the archived bytes, not an extrapolation from self-tests. Archive retention is finite (GitHub reports expiry 2027-03-14); retain a copy in the project's evidence store.

```sh
gh run download 49240267164 -R saitoasukakawaii/EONCardioCoupling -n continuous-native-beat-evidence -D evidence
python3 tools/independent_archive_energy.py evidence/biventricular_beat.csv evidence/biventricular_beat_audit.json energy_independent.json
```

The original report records 1,263 continuous windows, 0.8 to 1.6 s, one
midpoint restart replay, and a successful baseline audit. The independent
code checks both full and reduced trajectories, time grid, positive FV area,
SI conversions, the ideal valve law, storage pressures and mass balances,
native cell inventory, 0D energy identity and each signed interface exchange.

For each storage node, with x = V-V0 and U = E*x^2/2, the BE identity is
`delta U - (E1-E0)*x0^2/2 + E1*(x1-x0)^2/2 = p1*(V1-Vold)`.
Multiply native mmHg*mL terms by 133.322387415e-6 to obtain joules.
The domain identity additionally includes nonnegative R*q^2*dt and signed
inward pressure work. Activation input is signed. For every junction j
the independent code checks `p_j*delta V_0D,j + W_1D,j`, and reports
the sum of absolute residuals over the beat separately for each junction
to prevent cancellation across time and across interfaces.

## Executed result

| Quantity | Maximum (both trajectories) | Limit |
|---|---:|---:|
| Step 0D energy balance (J) | 3.2959746043559335e-16 | 2e-9 |
| Cumulative 0D domain energy balance (J) | 3.4211050875879168e-15 | 2e-7 |
| Storage identity (J) | 2.3879552848993235e-16 | 5e-10 |
| Branch work identity (J) | 3.7947076036992655e-19 | 5e-10 |
| Interface work per step (J) | 1.3848311061250007e-16 | 5e-11 |
| Per-interface L1 work over beat (J) | 7.784029497359679e-16 | 2e-8 |
| Cumulative signed interface work (J) | 1.6540859393981977e-16 | 2e-8 |
| Global inventory drift (m3) | 6.505213034913027e-19 | 2e-10 |
| Junction balance (m3) | 1.318195024164505e-19 | 1e-15 |
| FV inventory change (m3) | 1.288962461316881e-19 | 2e-15 |

All 18 gates passed. The original and independent energy tolerances remain
unchanged; the new per-interface L1 gate uses the existing cumulative
interface tolerance applied to each interface individually.

The full-field heart had active input 0.3437729529492557 J, BE dissipation
0.0007038923788990504 J, resistive dissipation 0.09524978347534381 J,
inward port work -0.2697305941788962 J and stored energy change
-0.02191131708387998 J. The bed had zero activation input and resistive
dissipation 0.30583857382707735 J.

Independent fault injection on the same archived evidence rejected seven
cases: altered pressure work (+1e-6 J), chamber pressure (+1 mmHg), port
exchange (+1e-9 m3), chamber volume (+1 mL), discontinuous time grid,
zero cell area, and incorrect original digest. For the first six, the
mutated raw hash was recomputed in the copy of the receipt so numerical
or structural gates, rather than only the digest, were exercised.

## Acceptance boundary

PASS for the discrete 0D energy balance and matched pressure-work
interfaces in this one archived native beat. NOT qualified: native 1D
complete beat FV energy closure (face energy flux/source terms are absent
in this archive), periodic convergence, inertial/dynamic valve full-beat
validation, literature waveform or clinical accuracy. The separate
native FV energy ledger (#63) addresses a different local step case.
No claim that the current main contains the full stacked native beat
development; this receipt is tied to the exact source-run head.
