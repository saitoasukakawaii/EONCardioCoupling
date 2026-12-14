# Independent original B4 external 0D–1D evidence review

The original Boileau aortic-bifurcation (B4) external-Coupler evidence passes
an independent offline replay. This closes the independent **historical B4
archive** review; it does not transfer acceptance to a different solver or
release candidate. No native trajectory was recomputed, no reference was
phase-fitted, and no original acceptance limit was changed.

## Exact evidence

- Original workflow: [49273332580](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273332580).
- Successful B4 job: [151606453927](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273332580/job/151606453927).
- Result artifact: `16755247791`, `491319208` bytes,
  SHA-256 `bed1bc0639baeba258dd3e9a6ec078fcfb87e23710b5d128971d5ae4e23324e8`.
- Original author artifact: `16745860186`, `72524613` bytes,
  SHA-256 `25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b`.
- Executed Coupling revision: `57e40987920b4c5d1d72b3e8d2e228f7e59cd229`.
- Executed Cardio0D revision: `01d285332ca03dda19558f3aeb7b230e3ce13f57`.
- Executed Cardio1D revision: `bdcadfe75d8cf5201c5008143ec2ad5d664f0e71`.
- Declared native executable SHA-256:
  `cd30ce12efff1edc631a50b0346f5fa54d44fc4d3dc834cafed50d628cbeaa8a`.
- Executed independent reviewer SHA-256:
  `d725f589da369f17e8df9a6a6da7be265cab7b856aaaa116d05b722d1892069d`.
- Committed receipt SHA-256:
  `52346d5d2e1bdb9d6639ec60a8a74ca9c16b0ea5da5d1765d8cff3ceb44b7c05`.

The exact report is
`validation/receipts/boileau-b4-independent-review.json`. It records 70
consumed input/output member digests and four original author-member
digests. The data comes from the original author's FVM aorta and iliac
midpoint tables; the README fixes the covered reference beat at
28.6–29.7 seconds. The reviewer reconstructs that beat, converts kPa and
mL/s to SI, and independently evaluates the original Fourier inlet using
a restricted expression parser.

## What was recomputed from raw data

`validation/review_boileau_b4.py` imports only Python standard-library
modules, NumPy and PyYAML. It imports no solver, source mapper, existing
project numerical verifier, or prior acceptance result. It checks both
ZIP byte digests before reading their contents. It compares the archived
configuration against a fixed three-vessel, two-load B4 registration,
including topology, wall properties, blood properties, original inlet,
both terminal RCR coefficients and all observation sites.

For each refinement it checks actual native cell centres and every
accepted clock, CFL limit, signed inlet volume, terminal exchange,
capacitor history and inventory. Both terminal RCR updates are
independently reconstructed in SI:

\[
P_c^{n+1} =
\frac{C P_c^n + h P_\mathrm{port}^{n+1}/R_p}
     {C+h(1/R_p+1/R_d)},\qquad
\Delta V_\mathrm{in} = h\frac{P_\mathrm{port}^{n+1}-P_c^{n+1}}{R_p}.
\]

The original distal pressure is zero. Distal outflow, storage change,
two interface balances, native 1D inventory and the accumulated total
mass ledger are checked separately. The sampled native volumes,
capacitor pressures and cumulative fluxes are tied to the actual window
indices, including repeated end/start samples across beats. The last
three sampled beats must meet the existing periodicity threshold. The
exported comparison waveform must equal the recorded native final beat.

| Level | Cells per vessel | Total cells | Macro step (s) | Accepted windows |
|---|---:|---:|---:|---:|
| space_coarse | 6 | 18 | 0.000034375 | 1,024,000 |
| space_medium | 12 | 36 | 0.000034375 | 1,024,000 |
| fine | 24 | 72 | 0.000034375 | 1,024,000 |
| time_coarse | 24 | 72 | 0.0001375 | 256,000 |
| time_medium | 24 | 72 | 0.00006875 | 512,000 |

All **3,840,000** accepted windows pass. The pressure/flow errors are
integrated exactly for the piecewise-linear interpolants on the union
of source and simulation time knots; endpoint extrapolation and fitted
phase offsets are rejected.

| Channel | Fine/reference RMSE | Original RMSE limit | Apparent spatial order | Apparent temporal order |
|---|---:|---:|---:|---:|
| Aorta midpoint pressure | 8.846400971607313 Pa | 169.0376425742574 Pa | 1.6339663569555765 | 1.0007459992430063 |
| Aorta midpoint flow | 2.8317390184136535e-8 m³/s | 1.510645724e-6 m³/s | 2.137736611272507 | 0.9421326825064262 |
| Iliac midpoint pressure | 8.539473595396677 Pa | 170.40167128712875 Pa | 1.6759561600366262 | 0.9982389387745708 |
| Iliac midpoint flow | 3.773594451038763e-8 m³/s | 5.43640332e-7 m³/s | 1.844081925501264 | 0.9950932805363731 |

The original minimum apparent order remains 0.5. The corresponding
signed net-volume errors are `-7.099558658050825e-10` and
`-1.478204473609991e-10` m³ per beat for the aorta and iliac observation
sites. Both remain within the original registered integral limits.

Across all five resolutions:

- Maximum cumulative global mass residual: `9.68696310453146e-14` m³,
  below the unchanged `1e-12` m³ limit.
- Maximum sampled global mass residual: `9.68696151938675e-14` m³.
- Maximum terminal interface residual: `1.6456936130574184e-18` m³.
- Maximum independent RCR pressure recurrence residual:
  `7.251317303577448e-9` Pa, below the unchanged `1e-3` Pa limit.
- Worst last-three-beat relative L2 difference across sampled P/Q/A:
  `6.196027595208436e-7`, below the unchanged `1e-3` threshold.

## Reproduction and bounded controls

Use the exact original ZIP bytes:

```sh
python3 validation/review_boileau_b4.py \
  external-rcr-boileau-4-16755247791.zip \
  original-boileau-16745860186.zip new-b4-receipt.json
```

The local execution used Python 3.12.16, NumPy 2.3.5 and PyYAML 6.0.3.
It completed in 46.75 seconds with a measured maximum resident set of
146,740 KiB on the review host. These are review-cost observations,
not native-solver performance claims. The result ZIP contains
6,483,774,920 uncompressed bytes, including large logs; the reviewer
streams them without extracting the archive and holds at most 65,536
accepted-window rows in each numerical chunk. The original large logs
are hashed incrementally. Preserve both original ZIPs before their
GitHub artifact expiration.

`python3 validation/test_review_boileau_b4.py` passes 25 small controls.
They include an independently constructed signed two-load RC fixture
across streaming boundaries, exact linear-error integration, and refusal
of nonfinite values, duplicate windows, clock gaps, CFL violation,
changed second-load histories and recurrences, wrong exchange signs,
inlet units, inventory discontinuities, cumulative drift below every
local limit, truncated or extra rows, relabelled terminals, incomplete
reference coverage, array broadcasting, unsafe Fourier expressions,
wrong artifact digests, unsafe ZIP names, duplicate members and archive
size overflow. CI runs these controls without downloading the historical
large artifacts or recomputing any native trajectory.

## Qualification boundary

This is a published, prescribed-inflow, open-loop native 0D–1D case on
the recorded original source revisions. The archive records the
executable digest but does not contain an independently acquired binary.
The old driver did not record native 0D internal-substep counters. The
independent single-step RCR recurrence is consistent with the stored
macro-step evidence; it is not new internal-substep instrumentation.

The raw exported traces do not contain an internal bifurcation-node
endpoint ledger or the endpoint pressure gradients. Those conditions,
the original 3D/DCG comparisons and radius-change metrics are outside
this independent review. B3 recovery, later changes to the pressure-port
adapter, and a fixed-version GUI release remain separately qualified.
Use targeted impact tests for later code changes; do not repeat these
3.84 million accepted windows merely to refresh this receipt.
