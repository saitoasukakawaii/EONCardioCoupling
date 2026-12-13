#!/usr/bin/env python3
"""Compare independent 1/2-rank native exchange receipts, no kernel calls."""
import csv, math, pathlib, sys

def read(path):
    with path.open(newline="") as stream:
        rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(stream)]
    if len(rows)!=2 or not all(math.isfinite(v) for row in rows for v in row.values()):
        raise ValueError("Incomplete native FSI exchange")
    cumulative=0.
    for row in rows:
        p,a,b=row["pressure_pa"],row["fs_in_m3"],row["zero_in_m3"]
        cumulative+=b
        if abs(a+b)>=1e-10 or abs(row["outward_work_j"]+p*a)>=1e-12:
            raise ValueError("Port volume or pressure-work mismatch")
        if abs(row["zero_storage_m3"]-cumulative)>=1e-10:
            raise ValueError("Native 0D cumulative inventory mismatch")
        if abs(row["volume_after_m3"]-row["volume_before_m3"]-a)>=5e-7+.03*abs(a):
            raise ValueError("Native FSI secant volume mismatch")
    return rows

a,b=(read(pathlib.Path(x)) for x in sys.argv[1:3])
for x,y in zip(a,b):
    if x.keys()!=y.keys():raise ValueError("Mismatched fields")
    for k,v in x.items():
        if not math.isclose(v,y[k],rel_tol=1e-6,abs_tol=1e-8):
            raise ValueError(f"MPI disagreement: {k}: {v} vs {y[k]}")
print("Independent 1/2-rank native FSI exchange audit passed")
