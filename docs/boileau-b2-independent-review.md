# VAL-09h6b: independent B2 original-data external-Coupler qualification

The actual external native 0D RCR + native 1D B2 common carotid artery
campaign completed successfully in PR #74. This review independently
replayed its original archived evidence locally, with Python 3.13.5,
NumPy 2.3.5 and PyYAML 6.0.3. Neither the solver nor an existing project
numerical verifier was called.

- Original run: https://github.com/saitoasukakawaii/EONCardioCoupling/actions/runs/49273332580
- B2 result artifact: 16746814823 (144233214 bytes)
- Result SHA-256: d31c476a8931ce2b71977cbffe49a4d40de869d840eea92bfa341c2ad3470d6b
- Original author artifact: 16745860186
- Author SHA-256: 25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b
- Executed source revisions: Coupling 57e40987920b4c5d1d72b3e8d2e228f7e59cd229,
  Cardio0D 01d285332ca03dda19558f3aeb7b230e3ce13f57,
  Cardio1D bdcadfe75d8cf5201c5008143ec2ad5d664f0e71.
- Reviewer SHA-256: 9cb431e716dde799ccf444ec24356b17272fcddf6e562f806bc9a6d83f6f90ad
- Receipt SHA-256: 5685624d8efb4e89045feb8c33e05bae2ed8bbe308649376e0465f5f42832afc

The reviewer verifies both artifact byte digests, independently parses the
original FVM author table and evaluates the original Fourier inlet with a
restricted AST evaluator, and binds 70 actually consumed input/output
members. The physical parameters and observation site are held fixed;
the actual cell centres match the 8/16/32-cell registered geometry.
All accepted clocks, inlet flux integrals, signed domain exchanges, SI
RCR backward-Euler recurrence, and cumulative mass inventory are checked
from 1,440,000 raw windows. The sampled trajectories are linked back to
the corresponding accepted windows, and the final waveforms are checked
against the exported comparison CSV. The final three beats are compared
using actual phase samples. No fitted phase or amplitude correction.

| Level | Cells | Macro step (s) | Windows |
|---|---:|---:|---:|
| space_coarse | 8 | 0.000034375 | 384000 |
| space_medium | 16 | 0.000034375 | 384000 |
| fine | 32 | 0.000034375 | 384000 |
| time_coarse | 32 | 0.0001375 | 96000 |
| time_medium | 32 | 0.00006875 | 192000 |

Fine-grid original FVM midpoint pressure RMSE: 8.464392778240194 Pa.
Flow RMSE: 3.767917831259747e-9 m3/s. Signed net volume error:
8.58826307975283e-14 m3/beat. These use an exact piecewise-linear error
integral over the union of the simulation and author time knots.

Pressure/flow apparent spatial order: 1.9365192055014253 and
1.881996230895963. Pressure/flow apparent temporal order:
0.9988212156025353 and 0.9782497301033374. The original minimum apparent
order of 0.5 and reference gates (165.62662665788318 Pa pressure RMSE,
2.4371044236234457e-7 m3/s flow RMSE) remain unchanged.

Across all five runs the maximum cumulative native global mass residual
is 4.578627191755731e-14 m3, maximum sampled global mass residual
4.578627787240469e-14 m3, maximum junction residual
1.629241404264045e-18 m3, and maximum RCR recurrence pressure residual
2.6531595614071493e-9 Pa. The worst last-three-beat relative L2
difference of the sampled P/Q/A channels is 3.5989939023408895e-10.
All five original native mass/RCR gates pass. Full result and input hashes
are retained verbatim in validation/receipts/boileau-b2-independent-review.json.

Reproduce from the exact original ZIP bytes:

    python3 validation/review_boileau_b2.py \
      external-rcr-boileau-2-16746814823.zip \
      original-boileau-16745860186.zip new-b2-receipt.json

The result artifact is approximately 144 MB compressed and 1.05 GB
uncompressed. Preserve both original ZIPs before artifact expiry.

## Scope and limitations

The independent reviewer covers original FVM midpoint P/Q, actual spatial
geometry and accepted macro-time grids, native BE recurrence and mass.
It does not independently validate endpoint pressure gradients, the
original 3D/DCG comparison or the radius-reference errors; the original
CI performed additional paper-specific tests. The native executable
digest is a recorded declaration, not a separately downloaded executable.
The old driver did not archive explicit 0D native internal-substep counters.
The evidence is consistent with the registered single-step RCR recurrence
but does not provide the newer substep instrumentation. This is a real
published open-loop native 0D–1D case, not a clinical or whole-circulation
validation. Do not promote it to acceptance of a later modified source
revision (including PR #83), or rerun its 1.44 million windows just to
refresh the receipt. Targeted impact/regression checks are required for
subsequent solver modifications. B3 and B4 remain separate evidence gates.
