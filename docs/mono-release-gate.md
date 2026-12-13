# MONO-18: fail-closed release gate

Run `python3 tools/test_mono_release_gate.py` for the gate's synthetic
logic tests. To assess a clean candidate checkout, run
`python3 tools/audit_mono_release.py path/to/evidence --report report.json`.
The exit status is nonzero until every MONO-10–18 requirement is both
implemented and independently accepted. The checked-in registry
deliberately identifies all remaining blockers; do not change an
implementation state merely to obtain a passing report.

Each required independent audit must be standardized as JSON:
schema_version=1, case_id=MONO-xx, source_commit=<full candidate SHA>,
status=pass, raw_artifacts=[{path:<relative evidence path>,sha256:<hash>}].
This is a manifest of the actual independent verifier's output, not a
substitute for numerical validation. The gate checks identity, hashes,
required scope and explicit implementation state; it does not prove a
scientific claim simply because someone wrote "pass" into a manifest.
Artifacts must remain inside the evidence directory. Prior receipts
from unchanged code can be cited separately, but a full release needs
candidate-bound independent evidence. No native performance or clinical
acceptance is asserted. The gate is expected to report blocked at upload.
