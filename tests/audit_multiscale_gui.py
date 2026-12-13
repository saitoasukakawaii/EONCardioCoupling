"""Independent native CSV conservation audit: reconstruct sums from raw port volumes."""
import csv
from collections import defaultdict
import json
import math
from pathlib import Path
import sys
p=Path(sys.argv[1])
def rows(name):
    with (p/name).open(newline="") as f:return list(csv.DictReader(f))
def finite(r,keys):
    a=[float(r[k]) for k in keys]
    assert all(math.isfinite(x) for x in a)
    return a
ledger=rows("ledger.csv"); interfaces=rows("interfaces.csv"); fields=rows("fields.csv"); raw=rows("exchanges.csv")
assert ledger and interfaces and fields and raw
by_junction=defaultdict(list);by_domain=defaultdict(list);seen=set()
for r in raw:
    t0,t1,v=finite(r,["t0_s","t1_s","inward_volume_m3"])
    assert t1>t0
    k=(t1,r["domain"],r["port"]);assert k not in seen;seen.add(k)
    by_junction[t1,r["junction"]].append(v);by_domain[t0,t1,r["domain"]].append(v)
max_inventory=0.;max_junction=0.;global_balance=0.
seen=set()
for r in ledger:
    t0,t1,dv,q,other,reported=finite(r,["t0_s","t1_s","delta_storage_m3","port_inward_m3","other_inward_m3","residual_m3"])
    k=(t0,t1,r["domain"]);assert k not in seen and k in by_domain;seen.add(k)
    reconstructed=math.fsum(by_domain[k]);assert abs(reconstructed-q)<1e-16
    err=abs(dv-reconstructed-other);max_inventory=max(err,max_inventory)
    assert abs((dv-q-other)-reported)<1e-16 and err<1e-11
    global_balance+=dv-other
assert seen==set(by_domain)
seen=set()
for r in interfaces:
    t,residual=finite(r,["time_s","residual_m3"])
    k=(t,r["junction"]);assert k not in seen and k in by_junction;seen.add(k)
    reconstructed=math.fsum(by_junction[k])
    assert abs(reconstructed-residual)<1e-16 and abs(reconstructed)<1e-11
    max_junction=max(max_junction,abs(reconstructed))
assert seen==set(by_junction)
assert abs(global_balance)<=len(ledger)*1e-11+len(interfaces)*1e-11
max_flow=0.
for r in fields:
    x,a,q,pres=finite(r,["x_m","area_m2","flow_m3_s","pressure_pa"]);assert a>0 and x>0
    max_flow=max(max_flow,abs(q))
assert max_flow>1e-12
assert json.loads((p/"complete.json").read_text())["status"]=="completed"
print(json.dumps({"max_inventory_m3":max_inventory,"max_junction_m3":max_junction,"max_flow_m3_s":max_flow,"global_budget_m3":global_balance}))
