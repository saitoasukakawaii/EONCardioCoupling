#!/usr/bin/env python3
"""Verify raw distributed pressure-slot, correction and scaling receipts."""
import csv, hashlib, json, math, pathlib, sys

def read(path, ranks):
    with path.open(newline="") as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    if len(rows)!=4 or {r["junctions"] for r in rows}!={8,32,2048,8192}:
        raise ValueError("incomplete distributed evidence")
    for r in rows:
        if not all(math.isfinite(x) for x in r.values()) or r["ranks"]!=ranks:
            raise ValueError("invalid distributed evidence")
        n=r["junctions"]
        if r["max_error"]>=1e-8 or r["iterations"]<=0 or r["matvecs"]<=0 or r["wall_s"]<0:
            raise ValueError("distributed correction or timing receipt invalid")
        if r["reduced_residual"]<0 or r["full_residual"]<0:
            raise ValueError("invalid residual norm")
        if not r["concentrated"]:
            if r["max_slots"]>min(n,math.ceil(n/ranks)+1) or r["sum_slots"]>n+ranks:
                raise ValueError("unexpected global pressure replication")
    return {"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"rows":rows}

if len(sys.argv)!=4:raise SystemExit("rank1.csv rank2.csv report.json required")
a=read(pathlib.Path(sys.argv[1]),1);b=read(pathlib.Path(sys.argv[2]),2)
report={"status":"pass","scope":"rank-local synthetic domains; MPI interface ownership, correction and slot counts; CI wall time observational only","rank1":a,"rank2":b}
pathlib.Path(sys.argv[3]).write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
