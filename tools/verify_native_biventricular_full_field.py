#!/usr/bin/env python3
"""Independent postprocessing of phase-resolved native biventricular evidence."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

PHASES = (.08, .24, .44, .68)
WINDOWS = 3
CELLS = 20
DX = .1 / CELLS
PA = 133.322387415
ML = 1e-6
LEDGER = ("phase,k,mode,t0,t1,max_dt1,iterations,internal,restart_replayed".split(",")
          + [f"{p}{j}" for p in ("p0_", "p1_", "pr_") for j in range(4)]
          + [f"{p}{j}" for p in ("q_", "qr_") for j in range(8)]
          + [f"work_{j}" for j in range(4)])
ZERO = "phase,k,domain,kind,index,x0,y0,x1,y1,xr,yr".split(",")
FIELD = "phase,k,vessel,cell,a0,q0,a1,q1,ar,qr".split(",")
# Explicitly bound this synthetic case, independent of solver tolerances.
LIMITS = {
    "pressure_law_mmhg": 1e-8,
    "port_pressure_mmhg": 1e-8,
    "branch_flow_ml_s": 1e-7,
    "node_mass_m3": 2e-15,
    "domain_exchange_m3": 2e-15,
    "junction_m3": 1e-15,
    "fv_inventory_m3": 2e-15,
    "segment_inventory_m3": 2e-13,
    "native_work_j": 2e-12,
    "reference_pressure_pa": 1e-3,
    "reference_0d_pressure_mmhg": 1e-5,
    "reference_0d_volume_ml": 1e-6,
    "reference_0d_flow_ml_s": 1e-5,
    "reference_exchange_m3": 2e-15,
    "reference_area_m2": 1e-12,
    "reference_flow_m3_s": 1e-10,
}
# Hard-coded source-bound native_fixture.hpp topology: (from,to,R,ideal diode).
HEART = ((0,1,.03,True),(1,4,.03,True),(2,3,.03,True),(3,5,.03,True),
         (5,0,.15,False),(4,6,.1,False),(7,2,.1,False))
BED = ((0,1,.1,False),(1,2,1.,False),(2,3,.1,False))
HEART_EP = (.15,.12,.12,.1,.8,.2,0.,0.)
HEART_EA = (.1,1.5,.08,.5,0.,0.,0.,0.)
BED_EP = (0.,.3,.1,0.)


def rows(data, fields):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames != fields:
        raise ValueError("unexpected evidence schema")
    for row in reader:
        if None in row or any(v is None for v in row.values()):
            raise ValueError("ragged evidence")
        yield row


def take(it, index):
    row = next(it, None)
    if row is None or any(row[key] != str(value) for key,value in index.items()):
        raise ValueError("missing, duplicate or unordered evidence")
    return row


def nums(row, names):
    v = [float(row[n]) for n in names]
    if not all(math.isfinite(x) for x in v):
        raise ValueError("nonfinite evidence")
    return v


def heart_elastance(t):
    # Independently evaluate the documented pinned native time law, HR 75.
    T = 60./75.
    x = t % T
    tv = .714*(-.33*T*T+.69*T+.029)
    ta = .6*tv
    tau = (30.2*math.exp(-75./81.2)+31.4)*.001
    age = (x-(T-ta-.05)) % T
    atrium = .5*(1-math.cos(math.pi*age/ta)) if age<2*ta else 0.
    if x<=tv:
        angle = math.pi*x/tv
        vent = .5*(1-math.cos(angle))+math.exp(-(T-tv)/tau)*math.cos(angle/2)
    else:
        vent = math.exp(-(x-tv)/tau)
    return [p+a*f for p,a,f in zip(HEART_EP,HEART_EA,(atrium,vent,atrium,vent,0.,0.,0.,0.))]


def audit(ledger_data, zero_data, cell_data):
    l,z,f = iter(rows(ledger_data,LEDGER)),iter(rows(zero_data,ZERO)),iter(rows(cell_data,FIELD))
    maxima = dict.fromkeys(LIMITS,0.)
    valve_open = [0]*4
    valve_closed = [0]*4
    segments = []
    restart_count = 0
    def measure(key,x):
        if not math.isfinite(x):
            raise ValueError("nonfinite residual")
        maxima[key] = max(maxima[key],abs(x))
    for phase,start in enumerate(PHASES):
        previous = None
        initial_inventory = None
        for k in range(WINDOWS):
            index = {"phase":phase,"k":k}
            row = take(l,index)
            t0,t1,maxdt,it,internal,restart = nums(row,("t0","t1","max_dt1","iterations","internal","restart_replayed"))
            mode = "linear" if k%2 else "held"
            expected_restart = phase==2 and k==1
            h = t1-t0
            if (row["mode"]!=mode or t0!=(start if previous is None else previous["end"])
                or not (0.<h<.0002 and h<.52*maxdt)
                or abs(h-min(.00015,.2*maxdt))>1e-15
                or not (it==int(it) and 0<it<=24 and 0<=internal<=1e-11)
                or restart!=int(expected_restart)):
                raise ValueError("invalid phase, grid, convergence or restart receipt")
            restart_count += int(restart)
            p0,p1,pr = [nums(row,[f"{prefix}{i}" for i in range(4)]) for prefix in ("p0_","p1_","pr_")]
            q,qr = [nums(row,[f"{prefix}{i}" for i in range(8)]) for prefix in ("q_","qr_")]
            work = nums(row,[f"work_{i}" for i in range(4)])
            if previous is not None and p0!=previous["p"]:
                raise ValueError("interface predecessor discontinuity")
            for a,b in zip(p1,pr):
                measure("reference_pressure_pa",a-b)
            for a,b in zip(q,qr):
                measure("reference_exchange_m3",a-b)
            accepted = {"end":t1,"p":p1}
            total_before = total_after = 0.
            for name,ep,edges,ports,port_junctions,local_q in (
                ("heart",heart_elastance(t1),HEART,(6,7),(0,3),q[:2]),
                ("bed",BED_EP,BED,(0,3),(1,2),q[6:])):
                n=len(ep)
                n0,n1,nr,b0,b1,br = [],[],[],[],[],[]
                for kind,count,d0,d1,dr in (("node",n,n0,n1,nr),("branch",len(edges),b0,b1,br)):
                    for i in range(count):
                        r=take(z,{**index,"domain":name,"kind":kind,"index":i})
                        x0,y0,x1,y1,xr,yr=nums(r,("x0","y0","x1","y1","xr","yr"))
                        if kind=="branch" and (y0!=0. or y1!=0. or yr!=0.):
                            raise ValueError("invalid branch shape")
                        d0.append((x0,y0));d1.append((x1,y1));dr.append((xr,yr))
                if previous is not None and (n0,b0)!=previous[name]:
                    raise ValueError("0D predecessor discontinuity")
                accepted[name]=(n1,b1)
                out=[0.]*n
                for j,(a,b,R,diode) in enumerate(edges):
                    flow=b1[j][0]
                    dp=n1[a][0]-n1[b][0]
                    expected=dp/R
                    if diode:
                        if flow<0. or (dp<=0. and flow!=0.):
                            raise ValueError("ideal valve violated unilateral law")
                        expected=max(0.,expected)
                        valve_open[j]+=int(flow>1e-6)
                        valve_closed[j]+=int(flow==0.)
                    measure("branch_flow_ml_s",flow-expected)
                    measure("reference_0d_flow_ml_s",flow-br[j][0])
                    out[a]+=flow;out[b]-=flow
                for i,E in enumerate(ep):
                    p,v=n1[i]
                    measure("reference_0d_pressure_mmhg",p-nr[i][0])
                    measure("reference_0d_volume_ml",v-nr[i][1])
                    if E>0.:
                        if min(v,n0[i][1],nr[i][1])<0.:
                            raise ValueError("negative storage volume")
                        measure("pressure_law_mmhg",p-E*(v-20.))
                        measure("node_mass_m3",ML*(v-n0[i][1]+h*out[i]))
                    elif v!=0. or n0[i][1]!=0. or nr[i][1]!=0.:
                        raise ValueError("pressure port cannot store volume")
                for i,j,exchange in zip(ports,port_junctions,local_q):
                    measure("port_pressure_mmhg",n0[i][0]-p0[j]/PA)
                    measure("port_pressure_mmhg",n1[i][0]-p1[j]/PA)
                    measure("domain_exchange_m3",exchange-h*out[i]*ML)
                before=ML*math.fsum(v for _,v in n0)
                after=ML*math.fsum(v for _,v in n1)
                measure("domain_exchange_m3",after-before-math.fsum(local_q))
                total_before+=before;total_after+=after
            before,after,history=[],[],[]
            for vessel in range(2):
                for cell in range(CELLS):
                    r=take(f,{**index,"vessel":vessel,"cell":cell})
                    a0,q0,a1,q1,ar,flowr=nums(r,("a0","q0","a1","q1","ar","qr"))
                    if min(a0,a1,ar)<=0.:
                        raise ValueError("nonpositive FV area")
                    if previous is not None and (a0,q0)!=previous["fv"][vessel*CELLS+cell]:
                        raise ValueError("FV predecessor discontinuity")
                    before.append(DX*a0);after.append(DX*a1);history.append((a1,q1))
                    measure("reference_area_m2",a1-ar)
                    measure("reference_flow_m3_s",q1-flowr)
            accepted["fv"]=history
            v0,v1=math.fsum(before),math.fsum(after)
            measure("fv_inventory_m3",v1-v0-math.fsum(q[2:6]))
            for j in range(4):
                p=p1[j] if mode=="held" else .5*(p0[j]+p1[j])
                measure("native_work_j",work[j]-p*q[2+j])
            for a,b in ((0,2),(3,6),(7,4),(5,1)):
                measure("junction_m3",q[a]+q[b])
            total_before+=v0;total_after+=v1
            if initial_inventory is None:
                initial_inventory=total_before
            measure("segment_inventory_m3",total_before-initial_inventory)
            measure("segment_inventory_m3",total_after-initial_inventory)
            previous=accepted
        segments.append({"phase_s":start,"end_s":previous["end"],"windows":WINDOWS})
    if any(next(it,None) is not None for it in (l,z,f)):
        raise ValueError("extra evidence")
    # A phase-sampled qualification must actually exercise valve switching regimes.
    # It does not require all four valve transitions within these short segments.
    if not any(a and b for a,b in zip(valve_open,valve_closed)):
        raise ValueError("no valve has both open and closed phase samples")
    if restart_count!=1:
        raise ValueError("missing restart receipt")
    failed=[key for key,value in maxima.items() if value>LIMITS[key]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,
            "scope":"12 bounded full-field windows at 4 cardiac phases; matched native reduced reference",
            "segments":segments,"limits":LIMITS,"maxima":maxima,
            "valves":{"order":["MV","AV","TV","PV"],"open_samples":valve_open,"closed_samples":valve_closed},
            "restart_replayed":restart_count,
            "sha256":{k:hashlib.sha256(v).hexdigest() for k,v in
                (("ledger",ledger_data),("zero",zero_data),("cells",cell_data))}}


def corrupt(data,field,value):
    records=list(csv.reader(io.StringIO(data.decode("utf-8"))))
    records[1][records[0].index(field)]=str(value)
    out=io.StringIO()
    csv.writer(out).writerows(records)
    return out.getvalue().encode()


def fault_injection(ledger,zero,cells):
    variants=[
        (corrupt(ledger,"work_0",1),zero,cells),
        (corrupt(ledger,"q_0",1),zero,cells),
        (ledger,corrupt(zero,"x1",10000),cells),
        (ledger,zero,corrupt(cells,"a1",-1)),
        (ledger,zero,corrupt(cells,"ar",1)),
        (ledger,zero,b"\n".join(cells.splitlines()[:-1])),
        (ledger,zero,corrupt(cells,"cell",1)),
    ]
    for data in variants:
        try:
            result=audit(*data)
        except ValueError:
            continue
        if result["status"]!="fail":
            raise AssertionError("corrupted biventricular evidence passed")
    return len(variants)


if __name__=="__main__":
    if len(sys.argv)!=5:
        raise SystemExit("usage: verify_native_biventricular_full_field.py ledger.csv zero.csv cells.csv audit.json")
    data=[pathlib.Path(x).read_bytes() for x in sys.argv[1:4]]
    result=audit(*data)
    if result["status"]=="pass":
        result["fault_injections_rejected"]=fault_injection(*data)
    text=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
    pathlib.Path(sys.argv[4]).write_text(text+"\n",encoding="utf-8")
    print(text)
    raise SystemExit(0 if result["status"]=="pass" else 1)
