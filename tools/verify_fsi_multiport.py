#!/usr/bin/env python3
import csv
import math
import pathlib
import sys

def read(path):
    with pathlib.Path(path).open(newline="") as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    if len(rows)!=2 or not all(math.isfinite(x) for row in rows for x in row.values()):
        raise ValueError("incomplete multiport evidence")
    last=0.
    for row in rows:
        if row["time_s"]<=last:
            raise ValueError("invalid accepted clock")
        last=row["time_s"]
        for tag in (1,7):
            inward=row[f"in{tag}_m3"]
            if abs(inward+row[f"other{tag}_m3"])>=1e-10:
                raise ValueError("junction balance")
            if abs(row[f"work{tag}_j"]+row[f"p{tag}_pa"]*inward)>=1e-12:
                raise ValueError("pressure work sign")
        total=row["in1_m3"]+row["in7_m3"]
        if abs(row["volume_after_m3"]-row["volume_before_m3"]-total)>=5e-7+.03*abs(total):
            raise ValueError("shared fluid inventory")
    return rows

a,b=map(read,sys.argv[1:3])
for x,y in zip(a,b):
    if x.keys()!=y.keys() or any(not math.isclose(v,y[k],rel_tol=1e-6,abs_tol=1e-8) for k,v in x.items()):
        raise ValueError("MPI multiport discrepancy")
print("Independent two-port 1/2-rank exchange audit passed")
