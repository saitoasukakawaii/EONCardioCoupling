# VAL-10c4b4 — retained native FV replay

The original continuation executable still uses only the state overlay.
The replay job runs after the paired continuation and BE checks pass. It
checks out the same revision, builds the diagnostic target separately,
and downloads the continuation evidence from that workflow run.

For each trajectory start from a round-tripped converged checkpoint.
At each window verify the committed clock and every predecessor A/Q value,
apply the recorded held pressures and check the native exchange. Roll
back the diagnostic trial. The native fixed-field acceptance path checks
the ordinary FV update before installing the recorded endpoint for the
next window. Neither coupled solver advances during offline replay.

The audit binds the manifest, checkpoint, continuation and energy
receipts and raw files by SHA-256. Global window numbers link the
replayed cells and faces to phase-local accepted states and ports.
Each of 40 phases retains its own totals and maxima. Whole-beat checks
use cumulative absolute residuals and compare storage change and signed
external pressure work against the separately audited energy receipt.
The reconstruction defect and friction remain distinct. A small residual
qualifies the discrete accounting only.

## Replay retained data

Use the same source revisions and diagnostic overlays as the workflow.
With the extracted continuation artifact in retained and replay_complex_fv
on PATH, run the following commands from the repository
root with fresh output paths.

```sh
python3 validation/replay_complex_fv.py retained inputs.txt --prepare
replay_complex_fv retained/manifest.json retained/source-converged.chk inputs.txt replayed
python3 validation/replay_complex_fv.py retained replayed
```

The short job independently compares eight live and restored windows and
requires byte-identical cell and boundary records plus rejection of
truncated input. Both observers use the difference between the accepted
end and start clocks, matching the single native substep. Its receipt cannot stand in for a
whole-beat pass. If only the offline job fails, rerun that failed job using
the existing successful continuation artifact.
