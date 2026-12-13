#!/usr/bin/env python3
import csv,math,sys

def read(path):
    with open(path,newline="") as f:
        rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    if len(rows)!=2 or [r["tag"] for r in rows]!=[1.,2.] or not all(math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError("invalid native moving-plane receipt")
    if max(abs(r["area_m2"]/r["reference_area_m2"]-1.) for r in rows)<=1e-8:
        raise ValueError("no current-area change")
    for r in rows:
        if abs(r["raw_out_m3_s"]-r["native_out_m3_s"])>2e-12:
            raise ValueError("raw flux disagreement")
        if abs(r["inward_m3"]+.004*r["raw_out_m3_s"])>2e-13:
            raise ValueError("signed relative exchange disagreement")
        if abs(r["work_j"]-.004*r["pressure_pa"]*r["raw_out_m3_s"])>2e-13:
            raise ValueError("pressure work disagreement")
    return rows

a,b=map(read,sys.argv[1:3])
for x,y in zip(a,b):
    if x.keys()!=y.keys() or any(not math.isclose(v,y[k],rel_tol=1e-6,abs_tol=1e-8) for k,v in x.items()):
        raise ValueError("MPI moving ALE discrepancy")
print("Independent fixed-normal moving-plane area, volume and pressure-work audit passed")
