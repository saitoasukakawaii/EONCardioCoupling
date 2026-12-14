#!/usr/bin/env python3
"""Independent check of continuation after a native team checkpoint."""
import csv
import hashlib
import json
import math
import pathlib
import sys

src, dst = map(pathlib.Path, sys.argv[1:])
with src.open(newline="") as stream:
    rows = list(csv.DictReader(stream))
if len(rows) != 2:
    raise SystemExit("Expected two resumed native windows")
pmax = vmax = 0.0
last = 0.007
for step, row in enumerate(rows, 3):
    t = float(row["time_s"])
    p = float(row["max_pressure_error_pa"])
    v = float(row["max_volume_error_m3"])
    if int(row["step"]) != step or not all(map(math.isfinite, (t, p, v))):
        raise SystemExit("Invalid restart receipt")
    if t <= last or not (0 <= p <= 1e-9 and 0 <= v <= 1e-14):
        raise SystemExit("Native team restart discrepancy")
    last, pmax, vmax = t, max(pmax, p), max(vmax, v)
out = {"status": "pass", "scope": "same-partition native three-team restart continuation",
       "sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
       "max_pressure_error_pa": pmax, "max_volume_error_m3": vmax}
dst.write_text(json.dumps(out, indent=2) + "\n")
print(json.dumps(out))
