# VAL-09h8 — staged B3-only retry integration

This staging branch combines the exact PR #74 benchmark files, main
`2853bd60266ed8a48d157341a88463fdadd01b30`, and the exact five changed PR #83 files
from `8fd19182116c42904661f01d0ab65f093f0653fe`. The two original PR branches are not
changed here. PR #83 is **not accepted** by this staging commit.

The only common changed file between the original PR #74 and main is
CMakeLists.txt: the complete PR #74 change is an appended opt-in build
block. Append the block unchanged to main, preserving both existing
native adapter builds and all main additions.

For PR #74 only, the workflow selects B3 and restores the original
publisher artifact from run 49273332580, artifact 16745860186,
with SHA-256 25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b.
The source archive must match before unpacking; expiration or corruption
fails the job. No silent source substitution. The original pinned
upstream revisions, five grid/time levels, physics, solver limits and
reference gates are unchanged. Ordinary other PRs retain all three
benchmarks, and manual dispatch explicitly selects all or a single
benchmark. Retain original failed B3 evidence (artifact 16747742085).
Reuse the Ubuntu signed-source dependency installer from main.

Integration gate:
1. Wait for the original B4 run to complete and preserve its artifacts.
2. Review actual native PR #83 regression and affected CI; merge #83
   before treating its solver changes as accepted.
3. Reconcile this branch against the exact then-current main; only
   fast-forward PR #74 after checking its head and the verified tree.
4. Execute the targeted B3 retry; independently review all five real
   B3 trajectories and compare to the original reference and thresholds.
5. Retain the independently reviewed B2 result (PR #84) and the original
   B4 result at their original source revisions; do not relabel either
   as post-fix solver evidence. Determine targeted impact checks, and
   only repeat a complete previously passing benchmark if scientifically
   necessary. Review the B4 result before merge.

No new numerical success, CI success, cross-platform qualification or
production-release claim is made by this integration. The workflow
change is only a retry orchestration change, not numerical validation.
