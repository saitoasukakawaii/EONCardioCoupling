#!/usr/bin/env python3
"""Audit both continuous trajectories without invoking a solver."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

from beat_metrics import ventricular_metrics, self_test, PA_PER_MMHG as PA, M3_PER_ML as ML
from verify_native_biventricular_full_field import HEART, BED, BED_EP, heart_elastance

START,MIDDLE,FINISH=.8,1.2,1.6
CELLS=4
DX=.1/CELLS
PREFIXES=("full_","reduced_")
VECTORS=(("p_",4),("q_",8),("work_",4),("hp_",8),("hv_",8),("hq_",7),
         ("bp_",4),("bv_",4),("bq_",3),("a_",8),("f_",8))
SCALARS=("native_volume","heart_external","bed_external")
HEADER=["k","t0","t1","maxdt_full","maxdt_reduced","newton","internal","restart"]
for prefix in PREFIXES:
    HEADER.extend(prefix+key+str(i) for key,n in VECTORS for i in range(n))
    HEADER.extend(prefix+key for key in SCALARS)

# New coarse-grid continuous-beat gates, fixed before numerical execution.
# No changes to the preceding phase test or production solver tolerances.
LIMITS={
    "pressure_law_mmhg":1e-8,"port_pressure_mmhg":1e-8,
    "branch_flow_ml_s":1e-7,"node_mass_m3":2e-15,
    "domain_mass_m3":2e-15,"port_exchange_m3":2e-15,
    "junction_m3":1e-15,"fv_inventory_m3":2e-15,
    "native_inventory_m3":2e-15,"total_inventory_drift_m3":2e-10,
    "external_supply_m3":1e-15,"native_work_j":2e-12,
    "negative_valve_dissipation_j":1e-13,
    "trajectory_pressure_pa":.05,"trajectory_0d_pressure_mmhg":1e-3,
    "trajectory_0d_volume_ml":1e-4,"trajectory_0d_flow_ml_s":5e-3,
    "trajectory_exchange_m3":1e-12,"trajectory_area_m2":5e-11,
    "trajectory_flow_m3_s":1e-9,"ventricular_balance_ml":1e-5,
    "beat_ejection_difference_ml":1e-3,"beat_filling_difference_ml":1e-3,
    "beat_pv_work_difference_j":1e-4,
}


def read(data):
    reader=csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames!=HEADER:
        raise ValueError("unexpected beat evidence schema")
    for k,row in enumerate(reader):
        if None in row or any(v is None for v in row.values()) or row["k"]!=str(k):
            raise ValueError("missing, duplicate or malformed beat row")
        values={name:float(row[name]) for name in HEADER[1:]}
        if not all(math.isfinite(v) for v in values.values()):
            raise ValueError("nonfinite beat row")
        yield values


def snapshot(row,prefix):
    x={key[:-1]:[row[prefix+key+str(i)] for i in range(n)] for key,n in VECTORS}
    x.update({key:row[prefix+key] for key in SCALARS})
    return x


def audit(data, cycles=1):
    # Preserve the original one-beat receipt and limits. The multibeat caller
    # adds a separate periodic gate; passing these balances is not periodicity.
    if type(cycles) is not int or not (cycles == 1 or 3 <= cycles <= 12):
        raise ValueError("invalid measured cycle count")
    boundaries = [.8*(i+1) for i in range(1, cycles+1)]
    finish = boundaries[-1]
    maxima=dict.fromkeys(LIMITS,0.)
    previous={}
    initial={}
    history={prefix:[] for prefix in PREFIXES}
    transport={prefix:[[],[]] for prefix in PREFIXES}
    dissipation={prefix:[[] for _ in range(4)] for prefix in PREFIXES}
    valve_counts={prefix:{"open":[0]*4,"closed":[0]*4} for prefix in PREFIXES}
    times=[]
    steps=restart_count=iterations=0

    def measure(key,value):
        if not math.isfinite(value):
            raise ValueError("nonfinite reconstructed residual")
        maxima[key]=max(maxima[key],abs(value))

    def compare(key,a,b):
        for u,v in zip(a,b):
            measure(key,u-v)

    for k,row in enumerate(read(data)):
        t0,t1=row["t0"],row["t1"]
        dt=t1-t0
        df,dr=row["maxdt_full"],row["maxdt_reduced"]
        if not (df>0. and dr>0.) or k>=20000*cycles:
            raise ValueError("invalid beat CFL or step bound")
        if k==0:
            if t0!=START or t1!=START or any(row[x]!=0. for x in ("newton","internal","restart")):
                raise ValueError("invalid common initial phase")
        else:
            if (t0!=times[-1] or not t0<t1<=finish or (t0<MIDDLE<t1)
                    or any(t0 < b < t1 for b in boundaries)):
                raise ValueError("incomplete/noncontinuous full beat time grid")
            if not (0.<dt<=.0008+1e-15 and dt<=.4*min(df,dr)+1e-15):
                raise ValueError("unmatched BE/FV step")
            if not (row["newton"]==int(row["newton"]) and 0<=row["newton"]<=24
                    and 0<=row["internal"]<=1e-11 and row["restart"]==int(t0==MIDDLE)):
                raise ValueError("invalid solver or restart receipt")
            steps+=1
            restart_count+=int(row["restart"])
            iterations+=int(row["newton"])
        pair=[]
        for prefix in PREFIXES:
            x=snapshot(row,prefix)
            pair.append(x)
            if min(x["a"])<=0 or x["native_volume"]<=0:
                raise ValueError("nonpositive native FV area or inventory")
            if min(x["hq"][:4])<0:
                raise ValueError("negative ideal valve flow")
            for domain,ep,edges,ports,junctions,exchange in (
                ("h",heart_elastance(t1),HEART,(6,7),(0,3),x["q"][:2]),
                ("b",BED_EP,BED,(0,3),(1,2),x["q"][6:])):
                p,v,q=(x[domain+s] for s in ("p","v","q"))
                out=[0.]*len(ep)
                for j,(a,b,R,diode) in enumerate(edges):
                    dp=p[a]-p[b]
                    expect=max(0.,dp/R) if diode else dp/R
                    if diode and (q[j]<0. or (dp<=0. and q[j]!=0.)):
                        raise ValueError("unilateral valve law violated")
                    measure("branch_flow_ml_s",q[j]-expect)
                    out[a]+=q[j]
                    out[b]-=q[j]
                    if k and diode:
                        valve_counts[prefix]["open"][j]+=int(q[j]>1e-6)
                        valve_counts[prefix]["closed"][j]+=int(q[j]==0.)
                        loss=PA*ML*dt*dp*q[j]
                        measure("negative_valve_dissipation_j",min(0.,loss))
                        dissipation[prefix][j].append(loss)
                for i,E in enumerate(ep):
                    if E>0.:
                        if v[i]<0.:
                            raise ValueError("negative chamber volume")
                        measure("pressure_law_mmhg",p[i]-E*(v[i]-20.))
                        if k:
                            measure("node_mass_m3",ML*(v[i]-previous[prefix][domain+"v"][i]+dt*out[i]))
                    elif v[i]!=0.:
                        raise ValueError("pressure port cannot store volume")
                for i,j,vol in zip(ports,junctions,exchange):
                    measure("port_pressure_mmhg",p[i]-x["p"][j]/PA)
                    if k:
                        measure("port_exchange_m3",vol-dt*ML*out[i])
                if k:
                    dv=ML*(math.fsum(v)-math.fsum(previous[prefix][domain+"v"]))
                    measure("domain_mass_m3",dv-math.fsum(exchange))
            v1=DX*math.fsum(x["a"])
            total=ML*(math.fsum(x["hv"])+math.fsum(x["bv"]))+v1
            measure("native_inventory_m3",v1-x["native_volume"])
            measure("external_supply_m3",x["heart_external"])
            measure("external_supply_m3",x["bed_external"])
            if k==0:
                if any(x["q"]) or any(x["work"]):
                    raise ValueError("initial row must not contain a step exchange")
                initial[prefix]=total
            else:
                prior=previous[prefix]
                measure("fv_inventory_m3",v1-DX*math.fsum(prior["a"])-math.fsum(x["q"][2:6]))
                for a,b in ((0,2),(3,6),(7,4),(5,1)):
                    measure("junction_m3",x["q"][a]+x["q"][b])
                for j in range(4):
                    measure("native_work_j",x["work"][j]-x["p"][j]*x["q"][2+j])
                transport[prefix][0].append(x["q"][2])
                transport[prefix][1].append(-x["q"][5])
            measure("total_inventory_drift_m3",total-initial[prefix])
            history[prefix].append(x)
            previous[prefix]=x
        full,ref=pair
        if k==0 and full!=ref:
            raise ValueError("full and reduced initial physical states differ")
        for field,key in (("p","trajectory_pressure_pa"),("hp","trajectory_0d_pressure_mmhg"),
                          ("bp","trajectory_0d_pressure_mmhg"),("hv","trajectory_0d_volume_ml"),
                          ("bv","trajectory_0d_volume_ml"),("hq","trajectory_0d_flow_ml_s"),
                          ("bq","trajectory_0d_flow_ml_s"),("q","trajectory_exchange_m3"),
                          ("a","trajectory_area_m2"),("f","trajectory_flow_m3_s")):
            compare(key,full[field],ref[field])
        times.append(t1)

    if not times or times[-1]!=finish or steps<1000*cycles or restart_count!=1 or iterations==0:
        raise ValueError("no complete full-field beat, exact midpoint restart or Newton execution")
    metrics={}
    for prefix in PREFIXES:
        counts=valve_counts[prefix]
        if not all(a>0 and b>0 for a,b in zip(counts["open"],counts["closed"])):
            raise ValueError("all four valves must exercise both states during measured beat")
        if min(math.fsum(v) for v in transport[prefix])<=0.:
            raise ValueError("nonpositive net systemic transport")
        samples=history[prefix]
        r={}
        for name,node,inlet,outlet in (("LV",1,0,1),("RV",3,2,3)):
            m=ventricular_metrics(times,[s["hp"][node] for s in samples],
                [s["hv"][node] for s in samples],[s["hq"][inlet] for s in samples],
                [s["hq"][outlet] for s in samples])
            if min(m["ejection_ml"],m["filling_ml"])<=0.:
                raise ValueError("nonpositive ventricular ejection/filling")
            measure("ventricular_balance_ml",m["volume_balance_error_ml"])
            r[name]=m
        r["net_arterial_inward_m3"]=math.fsum(transport[prefix][0])
        r["net_venous_return_m3"]=math.fsum(transport[prefix][1])
        r["valve_dissipation_j"]=[math.fsum(v) for v in dissipation[prefix]]
        r["valve_samples"]=counts
        metrics[prefix[:-1]]=r
    for name in ("LV","RV"):
        for field,key in (("ejection_ml","beat_ejection_difference_ml"),
                          ("filling_ml","beat_filling_difference_ml"),
                          ("pv_path_work_j","beat_pv_work_difference_j")):
            measure(key,metrics["full"][name][field]-metrics["reduced"][name][field])
    failed=[key for key,v in maxima.items() if v>LIMITS[key]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,
            "scope":("synthetic coarse-grid continuous second cardiac beat; held pressure, matched one-step BE/FV, not periodic convergence" if cycles==1 else
                     "synthetic coarse-grid continuous multi-beat physical balances and full/reduced parity; not periodic convergence"),
            "start_s":START,"end_s":finish,"windows":steps,"newton_iterations":iterations,
            "restart_replayed":restart_count,"limits":LIMITS,"maxima":maxima,
            "metrics":metrics,"sha256":hashlib.sha256(data).hexdigest()}


def inject(data,field,value):
    rows=list(csv.reader(io.StringIO(data.decode("utf-8"))))
    rows[2][rows[0].index(field)]=str(value)
    out=io.StringIO()
    csv.writer(out).writerows(rows)
    return out.getvalue().encode()


def fault_injection(data):
    variants=[inject(data,"full_work_0",1),inject(data,"full_q_0",1),
              inject(data,"full_hv_1",1e6),inject(data,"full_a_0",-1),
              inject(data,"reduced_f_0","nan"),inject(data,"t0",0.),
              b"\n".join(data.splitlines()[:-1])]
    for bad in variants:
        try:
            result=audit(bad)
        except ValueError:
            continue
        if result["status"]!="fail":
            raise AssertionError("corrupted full-beat evidence passed")
    return len(variants)


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
        raise SystemExit(0)
    if len(sys.argv)!=3:
        raise SystemExit("usage: verify_native_biventricular_beat.py beat.csv audit.json")
    data=pathlib.Path(sys.argv[1]).read_bytes()
    result=audit(data)
    if result["status"]=="pass":
        result["fault_injections_rejected"]=fault_injection(data)
    text=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    pathlib.Path(sys.argv[2]).write_text(text+"\n",encoding="utf-8")
    print(text)
    raise SystemExit(0 if result["status"]=="pass" else 1)
