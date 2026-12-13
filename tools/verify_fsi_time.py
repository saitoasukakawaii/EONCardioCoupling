#!/usr/bin/env python3
"""Independent BDF2/generalized-alpha ledger audit of raw native stage flows."""
import csv,math,sys
def near(a,b,what,tol=2e-12):
    if not math.isfinite(a) or not math.isfinite(b) or abs(a-b)>tol*(1+abs(b)):
        raise ValueError(f"{what}: {a} vs {b}")
def audit(path):
    with open(path,newline="") as f:
        rows=[dict(r) for r in csv.DictReader(f)]
    if len(rows)!=8:raise ValueError("expected two four-step native histories")
    prev={}
    for row in rows:
        scheme=row.pop("scheme");r={k:float(v) for k,v in row.items()}
        if not all(map(math.isfinite,r.values())) or scheme not in ("bdf2","alpha"):
            raise ValueError("nonfinite or unknown time-map evidence")
        old=prev.get(scheme)
        step=1 if old is None else old["step"]+1
        if r["step"]!=step or r["order"]!=(1 if step==1 else 2):
            raise ValueError("wrong integration order or clock")
        h=r["h"];near(r["t1"],r["t0"]+h,"clock")
        near(r["t0"],0. if old is None else old["t1"],"time continuity")
        q=r["stage_q"];power=r["pstage"]*q
        if step==1:
            dv=h*q;rate=q;work=r["pstage"]*dv;power_rate=power;af=1.
        elif scheme=="bdf2":
            ratio=h/old["h"]
            a=(1+2*ratio)/(1+ratio)
            b=ratio*ratio/(1+ratio)
            # Reconstruct BDF2 derivative directly from accumulated increments.
            dv=(h*q+b*old["volume"])/a
            work=(h*power+b*old["work"])/a
            rate=q;power_rate=power;af=1.
        else:
            rho=.5;am=(3-rho)/(2*(1+rho));af=1/(1+rho);gamma=.5+am-af
            rate=(q-(1-am)*old["rate"])/am
            power_rate=(power-(1-am)*old["power"])/am
            dv=h*((1-gamma)*old["rate"]+gamma*rate)
            work=h*((1-gamma)*old["power"]+gamma*power_rate)
        near(r["eval_time"],r["t0"]+af*h,"stage time")
        near(r["pstage"],r["p0"]+af*(r["p1"]-r["p0"]),"stage pressure")
        if af==1.:near(q,r["end_q"],"endpoint flow")
        for field,value in (("volume",dv),("work",work),("rate",rate),("power",power_rate)):
            near(r[field],value,scheme+" "+field)
        if old:near(r["inventory_before"],old["inventory_after"],"native inventory continuity")
        prev[scheme]=r
        row["scheme"]=scheme
    if {k:v["step"] for k,v in prev.items()}!={"bdf2":4.,"alpha":4.}:raise ValueError("incomplete histories")
    return rows
a,b=map(audit,sys.argv[1:3])
for x,y in zip(a,b):
    if x["scheme"]!=y["scheme"]:raise ValueError("MPI scheme mismatch")
    for k,v in x.items():
        if k!="scheme":near(float(v),float(y[k]),"MPI "+k,1e-8)
print("Independent BDF2 and generalized-alpha stage transport/work audit passed")
