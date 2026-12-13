#!/usr/bin/env python3
"""Independent validation of raw native implicit and perturbed port responses."""
import csv, hashlib, json, math, pathlib, sys

def read(path):
    with path.open(newline="") as f:
        rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    expected={(s,i,j) for s in (1,2) for i in (0,1) for j in (0,1)}
    keys={(r["step"],r["row"],r["col"]) for r in rows}
    if len(rows)!=8 or keys!=expected or not all(math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError("Incomplete native derivative evidence")
    for r in rows:
        a,b=r["analytic_m3_pa"],r["fd_m3_pa"]
        if abs(a-b)>1e-10+2e-4*abs(b) or not 0<=r["linear_relative_residual"]<=1e-8:
            raise ValueError("Native tangent or true residual mismatch")
        if r["row"]==r["col"] and a<=0:
            raise ValueError("Invalid diagonal response")
        if r["row"]!=r["col"] and abs(a)<=1e-10:
            raise ValueError("Dropped cross-port derivative")
    return rows,{"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),
                 "max_absolute_error_m3_pa":max(abs(r["analytic_m3_pa"]-r["fd_m3_pa"]) for r in rows),
                 "max_relative_linear_residual":max(r["linear_relative_residual"] for r in rows)}

a,b=map(pathlib.Path,sys.argv[1:3])
one,sa=read(a);two,sb=read(b)
for x,y in zip(one,two):
    for k in ("step","row","col","analytic_m3_pa","fd_m3_pa"):
        if not math.isclose(x[k],y[k],rel_tol=1e-6,abs_tol=1e-12):
            raise ValueError("MPI native tangent mismatch")
scope=sys.argv[4] if len(sys.argv)==5 else "fixed-face BE native FSI implicit port tangent"
if len(sys.argv) not in (4,5):
    raise ValueError("Expected rank1, rank2, report and optional scope")
report={"status":"pass","scope":scope,"rank1":sa,"rank2":sb}
pathlib.Path(sys.argv[3]).write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
