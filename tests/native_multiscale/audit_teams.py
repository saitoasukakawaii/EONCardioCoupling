#!/usr/bin/env python3
"""Independent native-team trajectory/ledger comparison."""
import csv, hashlib, json, math, pathlib, sys
source, output = map(pathlib.Path, sys.argv[1:3])
with source.open(newline="") as f:
    rows = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
if len(rows) != 4:
    raise ValueError("missing team windows")
max_p = max_v = max_balance = 0.
previous = 0.
pressures = ("p_A", "p_interface", "p_V")
volumes = ("zero_A", "zero_V", "one_A", "one_B", "fsi_1", "fsi_7")
for k,r in enumerate(rows,1):
    if not all(math.isfinite(v) for v in r.values()) or r["step"] != k or r["t0"] != previous or r["t1"] <= previous:
        raise ValueError("invalid team receipt")
    previous = r["t1"]
    max_p = max(max_p, *(abs(r[p]-r["reference_"+p]) for p in pressures))
    max_v = max(max_v, *(abs(r[p]-r["reference_"+p]) for p in volumes))
    for a,b in (("zero_A","one_A"),("one_B","fsi_1"),("fsi_7","zero_V")):
        max_balance = max(max_balance, abs(r[a]+r[b]))
    if min(r[x] for x in ("newton_iterations","linear_iterations","matvecs"))<=0:
        raise ValueError("team linear solver not exercised")
if max_p>=1e-6 or max_v>=1e-11 or max_balance>=1e-10:
    raise ValueError("native team parity or junction mass balance failed")
report={"status":"pass","scope":"four-rank native three-team condensed Newton; not full-field monolithic",
        "max_pressure_error_pa":max_p,"max_volume_error_m3":max_v,"max_junction_balance_m3":max_balance,
        "sha256":hashlib.sha256(source.read_bytes()).hexdigest()}
output.write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
