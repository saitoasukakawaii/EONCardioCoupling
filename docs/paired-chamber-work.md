# Paired chamber work on accepted windows

Use the extracted continuation artifact after chamber-work generation.
For the eight-window diagnostic, append `--short`. Both variants require
the corresponding upstream receipt and chamber-work/summary.json.

```sh
python3 validation/test_compare_chamber_work.py
python3 validation/compare_chamber_work.py retained > paired-work.json
```

The comparison reads signed SI states from raw/accepted_states.csv.
It checks matching digests and complete ordered time coverage, then
recomputes all eight trajectory totals without using the exported PV trace.
It requires exact agreement with the upstream backward Euler sums.
Receipt consistency assumes the upstream evidence comes from a trusted run.

With endpoint pressures p and q and signed volume increments x and y
(full and reduced respectively), the outward work difference is
−px + qy. The symmetric pressure term is −(p−q)(x+y)/2 and the volume
increment term is −(p+q)(x−y)/2. This assigns equal weight to both
trajectories. The reported rounding residual is the sum of the direct
differences less the two contributions. At roundoff scale the residual
can be comparable to the difference itself.

The signed sum can hide cancellation. Inspect absolute_difference_sum_j
and the first peak by absolute magnitude, which retains its sign, phase,
local window and endpoint time. Values are diagnostics in joules. No
new physical tolerance is imposed and a short trace cannot qualify a beat.
