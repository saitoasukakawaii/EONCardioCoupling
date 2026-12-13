"""Independent two-complete-beat audit of graph-built native closed loop.
No solver imports; differences between beats are reported, not assumed converged.
"""
import csv
import json
import math
from pathlib import Path
import sys

root=Path(sys.argv[1])
def read(name):
    with (root/name).open(newline="") as f:return list(csv.DictReader(f))
def finite(x):
    v=float(x)
    if not math.isfinite(v):raise ValueError("nonfinite raw output")
    return v
def require(ok,message):
    if not ok:raise ValueError(message)
period=.8
lumped=read("lumped.csv"); fields=read("fields.csv"); ledger=read("ledger.csv")
exchanges=read("exchanges.csv")
require(lumped and fields and ledger and exchanges,"missing raw output")
time=sorted({finite(r["time_s"]) for r in lumped})
require(abs(time[0])<1e-14 and abs(time[-1]-2*period)<1e-12,"not two complete beats")
require(len(time)%2==1,"phase sample count")
half=(len(time)-1)//2
for a,b in zip(time[:half+1],time[half:]):
    require(abs(b-a-period)<1e-10,"phase grid mismatch")
series={}
for r in lumped:
    k=(r["name"],r["quantity"]);t=finite(r["time_s"]);x=finite(r["value_si"])
    m=series.setdefault(k,{})
    require(t not in m,"duplicate lumped sample");m[t]=x
def channel(name,q):
    m=series[name,q];require(set(m)==set(time),"incomplete cardiac channel")
    return [m[t] for t in time]
def ranges(x,unit):
    return [{"min":min(x[i*half:(i+1)*half+1])/unit,"max":max(x[i*half:(i+1)*half+1])/unit} for i in range(2)]
hearts={}
for name in ["LV","RV","LA","RA"]:
    p=channel(name,"pressure_pa");v=channel(name,"volume_m3")
    require(min(v)>0 and max(p)>min(p),"inactive chamber or nonpositive volume")
    hearts[name]={"pressure_mmhg":ranges(p,133.322387415),"volume_ml":ranges(v,1e-6),
        "beat2_minus_beat1_max_pressure_pa":max(abs(p[i+half]-p[i]) for i in range(half+1)),
        "beat2_minus_beat1_max_volume_m3":max(abs(v[i+half]-v[i]) for i in range(half+1))}
# Independent complete phase comparison of every exported 1D cell A/Q/P.
spatial={}
for r in fields:
    k=(r["vessel"],r["cell"]);t=finite(r["time_s"])
    m=spatial.setdefault(k,{})
    require(t not in m,"duplicate spatial sample")
    m[t]=[finite(r[k]) for k in ("area_m2","flow_m3_s","pressure_pa")]
    require(m[t][0]>0,"nonpositive area")
require({k[0] for k in spatial}=={"artery","vein"},"expected both native vessels")
errors=[0.,0.,0.]
for m in spatial.values():
    require(set(m)==set(time),"incomplete spatial phase grid")
    for a,b in zip(time[:half+1],time[half:]):
        for i,(x,y) in enumerate(zip(m[a],m[b])):
            errors[i]=max(errors[i],abs(y-x))
# Check accepted raw exchanges and global closed inventory, not solver summary.
other=[finite(r["other_inward_m3"]) for r in ledger]
require(max(map(abs,other))<1e-15,"closed loop has external supply")
drift=math.fsum(finite(r["delta_storage_m3"]) for r in ledger)
require(abs(drift)<1e-9,"two-beat closed inventory drift")
port_transport=math.fsum(abs(finite(r["inward_volume_m3"])) for r in exchanges)
require(port_transport>1e-7,"insufficient native transport")
result={"cycles":2,"phase_intervals_per_cycle":half,"closed_inventory_drift_m3":drift,
        "absolute_port_transport_m3":port_transport,"chambers":hearts,
        "phase_matched_max_difference":{"area_m2":errors[0],"flow_m3_s":errors[1],"pressure_pa":errors[2]},
        "periodic_convergence_claimed":False}
(root/"two_beat_audit.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
print(json.dumps(result,allow_nan=False))
