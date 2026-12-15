# Seven-vessel retained beat | 23.2–24.0 s

The [numerical summary](../validation/reports/retained-beat/summary.json)
and [phase maxima](../validation/reports/retained-beat/phase-peaks.csv)
cover the synthetic 29-cell graph from [run 49478730666](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49478730666).
The run tested PR #89 at checkout 764c08e6. Later main changes, including
the reduced adaptive reversal guard, are outside this fixed-grid result.

Both trajectories used 5,360 accepted windows. From 23.6 s the restored
trajectory repeated 2,680 windows with identical sampled history and
final checkpoint. The largest normalized full/reduced difference across
841,520 comparisons was 4.220e-6 at phase 12, local window 46, channel
q/d0/p0. The worst continuation difference against the previous sampled
beat was 0.689865. Both use a limit of 1, with different comparison grids.

The sums of absolute coupled energy residuals were 6.579e-13 J (full)
and 1.731e-10 J (reduced). These measure discrete accounting. The
reconstruction defect and dissipation terms remain visible in fv_totals.
The result establishes neither continuum accuracy nor physiological validity.

## Offline reproduction

Save the original, unmodified Actions ZIPs under these names in one
directory. Repacking changes the SHA-256 digest. The artifacts are subject
to GitHub retention. The checked-in summary cannot replace the raw archives.

| Name | Original artifact |
| --- | --- |
| periodic.zip | [16849409030](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49450674242/artifacts/16849409030) |
| retained.zip | [16855602310](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49478730666/artifacts/16855602310) |
| chambers.zip | [16855387712](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49478730666/artifacts/16855387712) |
| fv.zip | [16855631408](https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49478730666/artifacts/16855631408) |

Run from the repository root with Python 3.12 and a new output directory.

```sh
python3 validation/reproduce_retained_beat.py archives reproduced
diff -ru validation/reports/retained-beat reproduced
python3 validation/test_retained_beat.py
```

The script checks all four archive digests before reading their contents.
It rebuilds the numerical receipts from the stored fields, checks both
trajectories and recomputes the cell and face ledger in a temporary
directory. It requires exact numerical JSON equality after converting
domain keys to strings, plus byte equality for the chamber trace and FV
receipt. Platform-dependent last-bit differences can fail this strict test.
The original six fault-control counts are checked, without repeating the
fault injections or advancing either solver. CI uses a lightweight snapshot
check and does not download artifacts.
