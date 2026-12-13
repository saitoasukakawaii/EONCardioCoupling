#!/usr/bin/env python3
"""Independent raw three-domain transport, inventory and work audit."""
import csv,hashlib,json,math,pathlib,sys
def read(path):
    with path.open(newline="") as f:rows=[{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
    if len(rows)!=4 or not all(math.isfinite(v) for r in rows for v in r.values()):
        raise ValueError("incomplete raw native ring evidence")
    maxima={"zero_m3":0.,"one_m3":0.,"fsi_m3":0.,"junction_m3":0.,"inventory_m3":0.}
    initial={k:rows[0][k+"_before"] for k in ("zero","one","fsi")}
    prev=initial.copy();last=0.;budget=0.;activity={"one":0.,"fsi":0.}
    for step,r in enumerate(rows,1):
        if r["step"]!=step or r["t0"]!=last or r["t1"]<=last:
            raise ValueError("accepted time discontinuity")
        last=r["t1"]
        for a,b in (("zero_A","one_A"),("one_B","fsi_1"),("fsi_7","zero_V")):
            residual=abs(r[a]+r[b]);maxima["junction_m3"]=max(maxima["junction_m3"],residual)
            if residual>=1e-10:raise ValueError("junction ledger failure")
            budget+=residual
        for name,ports in (("zero",("zero_A","zero_V")),("one",("one_A","one_B")),("fsi",("fsi_1","fsi_7"))):
            before,after=r[name+"_before"],r[name+"_after"]
            if before!=prev[name]:raise ValueError("inventory continuity failure")
            inward=math.fsum(r[k] for k in ports)
            error=abs(after-before-inward);limit=5e-7+.03*abs(inward) if name=="fsi" else 1e-12
            maxima[name+"_m3"]=max(maxima[name+"_m3"],error)
            if error>=limit:raise ValueError(f"{name} domain ledger: {error} >= {limit}")
            budget+=limit;prev[name]=after
            if name in activity:activity[name]+=sum(abs(r[k]) for k in ports)
        drift=abs(math.fsum(prev[k]-initial[k] for k in initial))
        maxima["inventory_m3"]=max(maxima["inventory_m3"],drift)
        if drift>=budget:raise ValueError("global inventory budget failure")
        for tag,p in (("1","p_interface"),("7","p_V")):
            if abs(r["fsi_work_"+tag]+r[p]*r["fsi_"+tag])>=1e-12:
                raise ValueError("pressure work sign failure")
    if min(activity.values())<=1e-9:raise ValueError("trivial spatial-domain transport")
    return rows,{"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"maxima":maxima,"activity_m3":activity,
                 "cumulative_inventory_budget_m3":budget}
a,b=map(pathlib.Path,sys.argv[1:3]);one,sa=read(a);two,sb=read(b)
for r,s in zip(one,two):
    for key in r:
        if key in ("iterations","model_trials"):continue
        if not math.isclose(r[key],s[key],rel_tol=1e-6,abs_tol=1e-9):
            raise ValueError(f"MPI mismatch in {key}")
report={"status":"pass","scope":"synthetic passive native 0D-1D-3D BE ring, not physiological accuracy",
        "steps":4,"rank1":sa,"rank2":sb}
pathlib.Path(sys.argv[3]).write_text(json.dumps(report,indent=2)+"\n")
print(json.dumps(report,indent=2))
