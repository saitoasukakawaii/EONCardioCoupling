#!/usr/bin/env python3
"""Independent paired-field qualification of the complex seven-vessel probes.

The comparison is between two production solver paths; the BE node/branch,
mass and held-pressure work checks below use only archived data and algebra.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
from collections import defaultdict

PA=133.322387415
PHASES=(.1,.3,.5,.7)
STEPS=16
HEADERS={
    "steps.csv":"probe,step,t0_s,t1_s,cfl_full_s,cfl_reduced_s,full_newton,full_internal,reduced_newton",
    "fields.csv":"probe,step,domain,object,index,quantity,full,reduced",
    "ports.csv":"probe,step,junction,domain,port,pressure_full_pa,pressure_reduced_pa,inward_full_m3,inward_reduced_m3,work_full_j,work_reduced_j",
    "domains.csv":"probe,step,domain,substeps_full,substeps_reduced,external_full_m3,external_reduced_m3",
}
LIMITS={
    "node_pressure_law_pa":1e-8*PA,"branch_flow_m3_s":1e-13,
    "node_mass_m3":2e-15,"port_pressure_pa":1e-8*PA,"port_exchange_m3":2e-15,
    "domain_mass_m3":2e-15,"junction_m3":1e-15,"total_inventory_drift_m3":2e-10,
    "native_work_j":2e-12,"external_m3":0.,
    "paired_junction_pressure_pa":.05,"paired_pressure_pa":1e-3*PA,
    "paired_volume_m3":1e-10,"paired_0d_flow_m3_s":5e-9,"paired_fv_flow_m3_s":1e-9,
    "paired_area_m2":5e-11,"paired_exchange_m3":1e-12,"paired_work_j":1e-8,
}


def need(ok,msg):
    if not ok:raise ValueError(msg)


def finite(x):
    v=float(x);need(math.isfinite(v),"nonfinite evidence");return v


def integer(s):
    v=int(s);need(str(v)==s and v>=0,"invalid index");return v


def read(raw,name):
    r=csv.DictReader(io.StringIO(raw.decode("utf-8"),newline=""),strict=True)
    need(r.fieldnames==HEADERS[name].split(","),"unexpected evidence header "+name)
    for x in r:
        need(None not in x and None not in x.values(),"malformed CSV row")
        yield x


def activation(t,hr,kind):
    T=60./hr;x=t%T;tv=.714*(-.33*T*T+.69*T+.029);ta=.6*tv
    tau=(30.2*math.exp(-hr/81.2)+31.4)*.001
    if kind=="liang_atrium":
        age=(x-(T-ta-.05))%T
        return .5*(1-math.cos(math.pi*age/ta)) if age<2*ta else 0.
    need(kind=="liang_ventricle","unsupported chamber activation")
    if x<=tv:
        angle=math.pi*x/tv
        return .5*(1-math.cos(angle))+math.exp(-(T-tv)/tau)*math.cos(angle/2)
    return math.exp(-(x-tv)/tau)


def audit(manifest,raw):
    need(set(raw)==set(HEADERS),"incomplete raw set")
    cfg=json.loads(manifest);dom=cfg["domains"];hr=cfg["settings"]["hr"]
    need(cfg["version"]==1 and hr==75 and len(dom)==10 and len(cfg["junctions"])==10,"registered graph changed")
    nodes={};edges={};vessels={};port_ids={};expected_fields={}
    for i,d in enumerate(dom):
        port_ids[i]=d["ports"];mandatory=set();optional=set()
        if d["dimension"]=="0d":
            ns={m["name"]:m for m in d["config"]["modules"] if m["type"] in ("C","Chamber","Pressure","Junction")}
            es={m["name"]:m for m in d["config"]["modules"] if m["type"] in ("R","Valve")}
            need(len(ns)+len(es)==len(d["config"]["modules"]) and all(m["from"] in ns and m["to"] in ns and m["R"]>0 for m in es.values()),"unsupported 0D physics")
            need({n for n,m in ns.items() if m["type"]=="Pressure"}==set(d["ports"]),"unregistered external reservoir")
            nodes[i]=ns;edges[i]=es
            mandatory={(n,k) for n in ns for k in ("pressure_pa","volume_m3")}|{(n,"flow_m3_s") for n in es}
        else:
            need(d["dimension"]=="1d","unsupported domain")
            vs={v["label"]:v for v in d["config"]["network"]}
            need(len(vs)==len(d["config"]["network"]) and all(2<=v["M"]<=8 and v["L"]>0 for v in vs.values()),"invalid coarse mesh")
            vessels[i]=vs
            mandatory={(n,j,k) for n,v in vs.items() for j in range(v["M"]) for k in ("area_m2","flow_m3_s")}
            optional={(n,j,"previous_area_m2") for n,v in vs.items() for j in range(v["M"])}
        expected_fields[i]=(mandatory,optional)
    need({n for vs in vessels.values() for n in vs}=={"aorta","artery1","artery2","vein1","vein2","pulmArtery","pulmVein"},"missing physical vessels")
    incidence={}
    for j in cfg["junctions"]:
        for p in j["ports"]:
            key=(p["model"],p["port"])
            need(key not in incidence,"duplicate junction port");incidence[key]=j["name"]
    need(set(incidence)=={(i,p) for i,ids in port_ids.items() for p in range(len(ids))},"incomplete incidence")
    steps={};fields=defaultdict(dict);ports=defaultdict(dict);receipts=defaultdict(dict);indices={}
    for r in read(raw["steps.csv"],"steps.csv"):
        k=(integer(r["probe"]),integer(r["step"]))
        need(k not in steps,"duplicate window")
        steps[k]={n:finite(v) for n,v in r.items() if n not in ("probe","step")}
    for r in read(raw["fields.csv"],"fields.csv"):
        p,k,i,j=(integer(r[n]) for n in ("probe","step","domain","index"));obj=r["object"];kind=r["quantity"]
        key=(obj,kind) if i in nodes else (obj,j,kind)
        if i in nodes:
            category="branch" if kind=="flow_m3_s" else "node"
            indexkey=(i,category,obj)
            need(indices.setdefault(indexkey,j)==j,"lumped index changed")
        d=fields[p,k,i];need(key not in d,"duplicate state sample")
        d[key]=(finite(r["full"]),finite(r["reduced"]))
    for r in read(raw["ports.csv"],"ports.csv"):
        p,k,i,j=(integer(r[n]) for n in ("probe","step","domain","port"));key=(i,j)
        need(key in incidence and r["junction"]==incidence[key] and key not in ports[p,k],"port identity mismatch")
        cols=("pressure_full_pa","pressure_reduced_pa","inward_full_m3","inward_reduced_m3")
        a=[finite(r[x]) for x in cols]
        if i in vessels:a.extend(finite(r[x]) for x in ("work_full_j","work_reduced_j"))
        else:need(not r["work_full_j"] and not r["work_reduced_j"],"fabricated 0D native work")
        ports[p,k][key]=a
    for r in read(raw["domains.csv"],"domains.csv"):
        p,k,i=(integer(r[n]) for n in ("probe","step","domain"));d=receipts[p,k]
        need(i not in d and r["substeps_full"]==r["substeps_reduced"]=="1","hidden native subcycling or duplicate domain")
        d[i]=(finite(r["external_full_m3"]),finite(r["external_reduced_m3"]))
    expected={(p,k) for p in range(4) for k in range(1,STEPS+1)}
    need(set(steps)==set(ports)==set(receipts)==expected,"missing or extra paired windows")
    need(set(fields)=={(p,k,i) for p in range(4) for k in range(STEPS+1) for i in range(len(dom))},"incomplete field sample set")
    for i in nodes:
        for category,items in (("node",nodes[i]),("branch",edges[i])):
            need({indices[i,category,n] for n in items}==set(range(len(items))),"native lumped order is not bijective")
    maxima=dict.fromkeys(LIMITS,0.)
    def measure(name,value):
        need(math.isfinite(value),"nonfinite residual");maxima[name]=max(maxima[name],abs(value))
    valve_counts={n:{"open":0,"closed":0} for es in edges.values() for n,m in es.items() if m["type"]=="Valve"}
    results=[];iterations=0;shape={}
    for p,start in enumerate(PHASES):
        t=start;initial=None;old=None;net_exchange=0.
        for k in range(STEPS+1):
            h=0.
            if k:
                r=steps[p,k];h=r["t1_s"]-r["t0_s"]
                need(r["t0_s"]==t and 0<h<=5e-5+1e-15 and h<=.4*min(r["cfl_full_s"],r["cfl_reduced_s"])+1e-15
                     and abs(h-min(5e-5,.4*min(r["cfl_full_s"],r["cfl_reduced_s"])))<=1e-15
                     and 0<=r["full_internal"]<=1e-11,"invalid matched accepted clock or convergence")
                need(all(r[n].is_integer() and 0<=r[n]<=24 for n in ("full_newton","reduced_newton")),"invalid Newton counts")
                iterations+=int(r["full_newton"]);t=r["t1_s"]
                need(set(ports[p,k])==set(incidence) and set(receipts[p,k])==set(range(len(dom))),"missing actual ports or domains")
            current=fields; inventories=[[],[]]
            for i in range(len(dom)):
                d=current[p,k,i];mandatory,optional=expected_fields[i]
                need(mandatory.issubset(d) and set(d).issubset(mandatory|optional),"incomplete physical state")
                need(shape.setdefault(i,set(d))==set(d),"native history layout changed")
                if k==0:need(all(a==b for a,b in d.values()),"different common initial states")
                for key,(a,b) in d.items():
                    quantity=key[-1]
                    gate={"pressure_pa":"paired_pressure_pa","volume_m3":"paired_volume_m3",
                          "flow_m3_s":"paired_0d_flow_m3_s" if i in nodes else "paired_fv_flow_m3_s",
                          "area_m2":"paired_area_m2","previous_area_m2":"paired_area_m2"}[quantity]
                    measure(gate,a-b)
                for side in (0,1):
                    def val(key):return d[key][side]
                    if i in nodes:
                        ns,es=nodes[i],edges[i];out=defaultdict(float);storage=[]
                        for n,m in es.items():
                            dp=val((m["from"],"pressure_pa"))-val((m["to"],"pressure_pa"))
                            q=val((n,"flow_m3_s"));expect=dp/PA*1e-6/m["R"]
                            if m["type"]=="Valve":
                                expect=max(0.,expect);need(q>=-1e-16,"negative ideal-valve flow")
                                if k and side==0:valve_counts[n]["open" if q>1e-12 else "closed"]+=1
                            measure("branch_flow_m3_s",q-expect);out[m["from"]]+=q;out[m["to"]]-=q
                        for n,m in ns.items():
                            v=val((n,"volume_m3"));pressure=val((n,"pressure_pa"));typ=m["type"]
                            if typ in ("C","Chamber"):
                                need(v>=0.,"negative storage")
                                E=1./m["C"] if typ=="C" else m["Ep"]+m["Ea"]*activation(t,hr,m["activation"])
                                measure("node_pressure_law_pa",pressure-PA*E*(v*1e6-m["V0"]))
                                if k:measure("node_mass_m3",v-old[i][(n,"volume_m3")][side]+h*out[n])
                                storage.append(v)
                            else:
                                need(abs(v)<=1e-15,"massless node stores volume")
                                if k and typ=="Junction":measure("node_mass_m3",h*out[n])
                        inventory=math.fsum(storage)
                        if k:
                            for j,n in enumerate(port_ids[i]):
                                x=ports[p,k][i,j]
                                measure("port_pressure_pa",val((n,"pressure_pa"))-x[side])
                                measure("port_exchange_m3",x[2+side]-h*out[n])
                    else:
                        storage=[]
                        for n,v in vessels[i].items():
                            a=[val((n,j,"area_m2")) for j in range(v["M"])]
                            need(min(a)>0.,"nonpositive native cell area")
                            storage.append(v["L"]/v["M"]*math.fsum(a))
                        inventory=math.fsum(storage)
                        if k:
                            for j in range(len(port_ids[i])):
                                x=ports[p,k][i,j];measure("native_work_j",x[4+side]-x[side]*x[2+side])
                                measure("paired_work_j",x[4]-x[5])
                    inventories[side].append(inventory)
                    if k:
                        ext=receipts[p,k][i][side];measure("external_m3",ext)
                        exchange=math.fsum(ports[p,k][i,j][2+side] for j in range(len(port_ids[i])))
                        measure("domain_mass_m3",inventory-prior_inventory[side][i]-exchange-ext)
            if k:
                grouped=defaultdict(list)
                for key,x in ports[p,k].items():
                    grouped[incidence[key]].append(x);measure("paired_junction_pressure_pa",x[0]-x[1]);measure("paired_exchange_m3",x[2]-x[3])
                    net_exchange+=abs(x[2])
                for x in grouped.values():
                    for side in (0,1):
                        need(all(y[side]==x[0][side] for y in x),"junction pressure mismatch")
                        measure("junction_m3",math.fsum(y[2+side] for y in x))
            else:initial=[math.fsum(x) for x in inventories]
            for side in (0,1):measure("total_inventory_drift_m3",math.fsum(inventories[side])-initial[side])
            prior_inventory=inventories;old={i:current[p,k,i] for i in range(len(dom))}
        need(net_exchange>0.,"zero transport phase probe")
        results.append({"probe":p,"start_s":start,"end_s":t,"windows":STEPS,"sum_absolute_port_exchange_m3":net_exchange})
    need(iterations>0 and any(v["open"]>0 for v in valve_counts.values()) and any(v["closed"]>0 for v in valve_counts.values()),"nontrivial nonlinear/valve coverage missing")
    failed=[name for name in LIMITS if maxima[name]>LIMITS[name]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,"scope":"four synthetic phase-local paired 16-window trajectories; matched one-step BE/FV; not complete beat or periodic refinement",
            "windows":len(steps),"newton_iterations":iterations,"probes":results,"valve_samples":valve_counts,
            "limits":LIMITS,"maxima":maxima,"manifest_sha256":hashlib.sha256(manifest).hexdigest(),
            "input_sha256":{k:hashlib.sha256(v).hexdigest() for k,v in raw.items()}}


def faults(manifest,raw):
    # Alter actual accepted evidence, not a fabricated numerical trajectory.
    def alter(name,column,value):
        rows=list(csv.reader(io.StringIO(raw[name].decode())))
        rows[1][rows[0].index(column)]=value
        out=io.StringIO();csv.writer(out).writerows(rows)
        return dict(raw,**{name:out.getvalue().encode()})
    cases=[alter("domains.csv","substeps_full","2"),alter("ports.csv","inward_full_m3","1"),
           alter("steps.csv","t0_s","0"),alter("fields.csv","full","nan"),
           dict(raw,**{"fields.csv":b"\n".join(raw["fields.csv"].splitlines()[:-1])})]
    for bad in cases:
        try:report=audit(manifest,bad)
        except ValueError:continue
        need(report["status"]=="fail","corrupted evidence passed")
    return len(cases)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("manifest",type=pathlib.Path)
    p.add_argument("raw",type=pathlib.Path);p.add_argument("receipt",type=pathlib.Path);a=p.parse_args()
    need(not a.receipt.exists() and not a.receipt.is_symlink(),"new receipt required")
    manifest=a.manifest.read_bytes();raw={k:(a.raw/k).read_bytes() for k in HEADERS}
    result=audit(manifest,raw)
    if result["status"]=="pass":result["fault_injections_rejected"]=faults(manifest,raw)
    with a.receipt.open("x",encoding="utf-8") as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))
    raise SystemExit(0 if result["status"]=="pass" else 1)
