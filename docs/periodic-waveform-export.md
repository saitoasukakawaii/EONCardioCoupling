# COUPLE-VAL-09e: fixed-site native periodic waveform extraction

The native eon-multiscale periodic runner retains two consecutive beats,
channel kinds and physical observation labels. Extract comparable waveforms
before using the independent literature refinement gate. Do not compare a
cell index across meshes or infer an instantaneous flow from a phase-bin
average. This is an archive-only postprocessor, not a native solver run.

## Mapping

Prepare one mapping manifest per native run in the archive directory, with
schema=1, a case_id, inputs, and observations. The six input keys are
complete, periodic, previous, last, channels, labels. Each value is a
file/sha256 pair pointing to the original, unchanged archive bytes:

| Key | Native output |
|---|---|
| complete | complete.json |
| periodic | periodic.json |
| previous | periodic_previous.csv |
| last | periodic_last.csv |
| channels | periodic_channels.csv |
| labels | periodic_labels.csv |

All paths are archive-relative; SHA-256 values must be canonical lowercase
64-digit hashes of the actual files. The six files and mapping must be
distinct. Specify the original physical site and the actual domain and
object labels, not guessed names. Example observations (illustrative only):

```json
[
  {"name":"aorta_p", "kind":"pressure", "domain":1, "object":"aorta",
   "site":"aorta at x=0.05 m from inlet", "x_m":0.05},
  {"name":"aorta_q", "kind":"flow", "domain":1, "object":"aorta",
   "site":"aorta at x=0.05 m from inlet", "x_m":0.05},
  {"name":"lv_p", "kind":"pressure", "domain":0, "object":"LV",
   "site":"left ventricle"}
]
```

Supported instantaneous kinds are pressure (Pa), flow (m3/s) and area (m2).
A 0D observation selects one unique lumped node or branch by domain, object,
and kind; omit x_m. A 1D observation must supply an explicit coordinate in
metres within the native cell-centre support. Select an exact cell centre
or linearly interpolate between its two bracketing centres; record both
channel identities and weights. No spatial extrapolation or temporal phase
fit is allowed. A boundary observation outside the cell-centre range needs
a separately qualified boundary trace. Interval-average interface flow
cannot be substituted for instantaneous point flow. Pressure/flow channels
are both required for the exported comparison bundle. Confirm flow direction
against the paper before specifying comparator orientation.

## Independent consecutive-beat check

Require completed and converged native periodic receipts, a previous beat,
consistent stability counts, and exactly the native phase grid
T*(j+1)/N on both beats. Recompute the maximum phase-matched scaled difference
over all reported native channels using their absolute tolerances and the
reported relative tolerance; require the result to agree with the native
receipt and be <= 1. This rechecks the last two beats, not the entire
declared convergence history or observer completeness.

Use the previous accepted beat's last endpoint as phase zero of the current
beat for instantaneous physical state. Do not force the current beat's
last value to equal the initial value. This preserves the measured remaining
periodic discrepancy. Subsequent samples are the original native phases;
there is no time resampling.

```sh
python3 tools/export_periodic_waveforms.py --self-test
python3 tools/export_periodic_waveforms.py mapping.json new-waveform-directory
```

The new output directory contains waveform.csv and receipt.json, published
together after successful extraction. The receipt binds the mapping and raw
source hashes, exact selected channels and weights, independent two-beat
error, phase-zero convention and output SHA-256. Use the waveform record in
the existing refinement manifest, adjusting the path relative to that
manifest. Preserve the original inputs, mapping and receipt. The exporter
cannot authenticate provenance, validate the reference site mapping, prove
native execution, establish full periodic convergence history, or demonstrate
literature acceptance by itself.

The manufactured regression exercises interpolation and instantaneous lumped
selection, true preceding-beat phase zero, convergence rejection, wrong
phase grid, out-of-domain coordinate, interval-mean-flow rejection, hash
tampering and refusal to replace an existing bundle. No original literature
case or native rerun is claimed here.
