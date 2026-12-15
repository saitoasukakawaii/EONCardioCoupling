# Cross-checking retained seven-vessel evidence

Use the unmodified extracted artifacts from a single trusted Actions run.
Check their archive digests and run identity before use. No solver, build
or copied files are required. Run from the repository root.

| Directory | Artifact |
| --- | --- |
| retained | native-complex-continuation-evidence |
| fv | native-complex-whole-beat-fv |
| chambers | native-complex-whole-beat-chambers |
| short | short-complex-fv-energy-evidence |

```sh
python3 validation/check_coupled_evidence.py retained --fv fv --chambers chambers > whole.json
python3 validation/check_coupled_evidence.py short --short > control.json
python3 validation/test_coupled_evidence.py
```

The chambers directory directly contains summary.json and pressure-volume.csv.
The FV directory contains replayed/. The short control uses only its own
directory. Consume output only on exit code zero. The coupling revision
is the checked-out commit, which can be the PR test merge commit.

The tool hashes all registered raw inputs, the replayed cell and face
files and chamber trace. It checks matching upstream revisions, the
registered periodic seed, checkpoint progression and exact restart hashes,
second-half coverage and the shared paired-window report. It independently
rebuilds backward Euler chamber sums and forward and reverse transport for
all vessel ends. See [work](paired-chamber-work.md) and
[transport](face-transport.md) for the sign conventions.

The output records artifact consistency and solver diagnostics. This
does not authenticate the provider or repeat the full upstream physics
audit. Short controls do not exercise the whole-beat checkpoint path.
