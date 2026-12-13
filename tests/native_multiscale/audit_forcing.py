#!/usr/bin/env python3
"""Independent audit of the raw true-residual forcing receipts."""
import csv, hashlib, json, math, pathlib, sys

def read(path):
    with path.open(newline="") as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    if not rows or {r["step"] for r in rows}!={1,2,3,4}:
        raise ValueError("missing native Newton windows")
    groups={}
    for r in rows:
        if not all(math.isfinite(v) for v in r.values()) or not 0<=r["achieved"]<=r["target"]<=.1:
            raise ValueError("native true residual exceeds forcing target")
        if r["strict_retries"]<0 or r["linear_iterations"]<=0:
            raise ValueError("invalid linear solve receipt")
        groups.setdefault(r["step"],[]).append(r["iteration"])
    for iterations in groups.values():
        if iterations!=list(range(1,len(iterations)+1)):
            raise ValueError("noncontiguous native forcing iterations")
    return {"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
        "newton_directions":len(rows),"max_forcing":max(r["target"] for r in rows),
        "max_achieved":max(r["achieved"] for r in rows)}

if len(sys.argv)!=4:raise SystemExit("rank1 rank2 output required")
report={"status":"pass","scope":"outer inexact Newton true residual in synthetic native three-domain ring",
    "rank1":read(pathlib.Path(sys.argv[1])),"rank2":read(pathlib.Path(sys.argv[2]))}
pathlib.Path(sys.argv[3]).write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
