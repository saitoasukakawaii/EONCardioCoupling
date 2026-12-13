#!/usr/bin/env python3
"""Independent CSV ledger verification; never imports or calls the C++ kernel."""
import csv, json, math, sys
from pathlib import Path

def verify(path):
    max_junction = max_inventory = max_domain = max_cumulative = 0.0
    prev_storage = [110e-6, 0., 250e-6, 0.]
    initial_total = math.fsum(prev_storage)
    t_old = 0.; count = 0; cumulative = 0.;
    min_chamber = float('inf'); max_p = -float('inf'); min_p = float('inf')
    with open(path, newline='') as f:
        for row in csv.DictReader(f):
            r = {k: float(v) for k,v in row.items()}
            assert all(math.isfinite(x) for x in r.values()) and r['time_s'] > t_old
            storage = [r['pump_m3'],r['artery_change_m3'],r['bed_m3'],r['vein_change_m3']]
            v = [(r[f'{domain}_in_m3'],r[f'{domain}_out_m3']) for domain in ('pump','artery','bed','vein')]
            # Ports 0/1 refer to inlet/outlet labels, but both fluxes point inward.
            junctions = [v[0][1]+v[1][0],v[1][1]+v[2][0],v[2][1]+v[3][0],v[3][1]+v[0][0]]
            max_junction = max(max_junction, *map(abs,junctions))
            max_domain = max(max_domain, *(abs(s-p-math.fsum(q)) for s,p,q in zip(storage,prev_storage,v)))
            max_inventory = max(max_inventory,abs(math.fsum(storage)-initial_total))
            cumulative += math.fsum(junctions)
            max_cumulative = max(max_cumulative,abs(math.fsum(storage)-initial_total-cumulative))
            min_chamber = min(min_chamber,storage[0],storage[2])
            pressures = [x for k,x in r.items() if k.startswith('p_')]
            min_p=min(min_p,*pressures);max_p=max(max_p,*pressures)
            prev_storage=storage;t_old=r['time_s'];count+=1
    assert count and min_chamber>0 and max_junction<1e-12 and max_domain<1e-14 and max_inventory<1e-10 and max_cumulative<1e-14
    return dict(rows=count,end_s=t_old,max_junction_residual_m3=max_junction,max_domain_balance_m3=max_domain,max_total_inventory_drift_m3=max_inventory,max_cumulative_ledger_error_m3=max_cumulative,min_chamber_m3=min_chamber,pressure_range_pa=[min_p,max_p])
if __name__=='__main__':
    result=verify(sys.argv[1]); print(json.dumps(result,indent=2))
    if len(sys.argv)>2: Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
