# VAL-10c3a sampled waveforms

Download index.html and open locally. The page is self-contained. The CSV uses
absolute seconds and elapsed milliseconds. Row 0 is the prior beat endpoint.
Each subsequent row contains endpoint pressures and chamber volumes plus
axial flows averaged over the preceding interval. Positive flow points from
vessel start to end. The PV paths have no artificial closing segment.

Rebuild from the extracted [artifact 16849409030](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49450674242/artifacts/16849409030)
from PR #87. The exporter pins qualification.json, audits the complete raw
record, matches the manifest and all six input hashes and checks all nine
integrated volumes before writing. No native run is needed.

```sh
python3 validation/export_periodic_waveforms.py periodic /tmp/val10c3a
diff -u validation/reports/val10c3a/waveforms.csv /tmp/val10c3a/waveforms.csv
diff -u validation/reports/val10c3a/index.html /tmp/val10c3a/index.html
python3 validation/test_periodic_waveforms.py
```

This synthetic 29-cell case covers 22.4–23.2 s only. It cannot establish
substep extrema, clinical accuracy or the full/reduced continuation result.
