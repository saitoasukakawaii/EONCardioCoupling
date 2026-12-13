"""Independent CSV conservation audit; does not call production numerical kernels."""
import csv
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
ledger=rows("ledger.csv"); interfaces=rows("interfaces.csv"); fields=rows("fields.csv")
assert ledger and interfaces and fields
max_inventory=0.;max_junction=0.
for r in ledger:
    dv,q,other,reported=finite(r,["delta_storage_m3","port_inward_m3","other_inward_m3","residual_m3"])
    err=abs(dv-q-other);max_inventory=max(err,max_inventory)
    assert abs((dv-q-other)-reported)<1e-16 and err<1e-11
for r in interfaces:
    residual,=finite(r,["residual_m3"]);max_junction=max(max_junction,abs(residual))
    assert abs(residual)<1e-11
max_flow=0.
for r in fields:
    x,a,q,pres=finite(r,["x_m","area_m2","flow_m3_s","pressure_pa"]);assert a>0 and x>0
    max_flow=max(max_flow,abs(q))
assert max_flow>1e-12
assert json.loads((p/"complete.json").read_text())["status"]=="completed"
print(json.dumps({"max_inventory_m3":max_inventory,"max_junction_m3":max_junction,"max_flow_m3_s":max_flow}))
