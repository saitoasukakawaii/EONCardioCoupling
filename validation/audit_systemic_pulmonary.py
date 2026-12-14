#!/usr/bin/env python3
"""Independent periodic transport and storage audit for VAL-10's synthetic circuit."""
import argparse
import hashlib
import json
import math
import pathlib
import sys

sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"tools"))
from audit_multiscale_periodic import audit,read_csv,need
from verify_literature_refinement import write_report

VESSELS={"aorta","artery1","artery2","vein1","vein2","pulmArtery","pulmVein"}
PORT_SITES={"systemic_out":("aorta","sn",1),
            "region1_in":("artery1","tn",-1),"region2_in":("artery2","tn",-1),
            "region1_return":("vein1","tn",-1),"region2_return":("vein2","tn",-1),
            "pulmonary_out":("pulmArtery","sn",1),"pulmonary_distal":("pulmArtery","tn",-1),
            "pulmonary_venous_in":("pulmVein","sn",1),"pulmonary_return":("pulmVein","tn",-1)}
LIMITS={"global_drift_m3":1e-9,"external_m3":0.,"phase_domain_balance_m3":1e-11,
        "beat_transport_abs_m3":2e-7,"beat_transport_rel":.005}

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def run(manifest,root):
    doc=json.loads(manifest.read_text())
    meta=json.loads((root/"periodic.json").read_text())
    base=audit(root,True)
    domains=doc["domains"];T=meta["period_s"];N=meta["phases"]
    need(doc["version"]==1 and N==doc["settings"]["periodic"]["phases"],"manifest/phase mismatch")
    _,labels=read_csv(root/"periodic_labels.csv")
    _,channels=read_csv(root/"periodic_channels.csv")
    _,last=read_csv(root/"periodic_last.csv")
    _,previous=read_csv(root/"periodic_previous.csv")
    kinds={r["channel"]:r["kind"] for r in channels}
    need(len(kinds)==len(channels) and set(kinds)=={r["channel"] for r in labels},"invalid label map")
    need(all(d["dimension"] in ("0d","1d") for d in domains),"unexpected storage domain")
    by_vessel={}
    for i,d in enumerate(domains):
        if d["dimension"]=="1d":
            for v in d["config"]["network"]:
                need(v["label"] not in by_vessel,"duplicate physical vessel")
                by_vessel[v["label"]]=(i,v)
    need(set(by_vessel)==VESSELS,"unexpected native vessel set")
    def col(i,obj,kind,cell=""):
        names=[r["channel"] for r in labels if r["domain"]==str(i) and r["object"]==obj and r["cell"]==cell and kinds[r["channel"]]==kind]
        need(len(names)==1,"missing or duplicate observation "+obj+" "+kind)
        return names[0]
    def val(row,key):
        x=float(row[key]);need(math.isfinite(x),"nonfinite physical value");return x
    def port(site):
        name,end,sgn=site
        i,v=by_vessel[name]
        ports=domains[i]["ports"]
        need(v[end] in ports,"expected external native port "+name)
        p=ports.index(v[end])
        key="q_d"+str(i)+"_p"+str(p)
        need(kinds.get(key)=="interface_inward_flow_m3_s","missing native port receipt")
        return key,sgn
    port_columns={k:port(v) for k,v in PORT_SITES.items()}
    # Derive all native storage channels from the compiled hydraulic graph.
    inventory={}
    chamber_cols={}
    for i,d in enumerate(domains):
        cells=[]
        if d["dimension"]=="0d":
            for m in d["config"]["modules"]:
                if m["type"] in ("C","Chamber"):
                    key=col(i,m["name"],"volume_m3")
                    cells.append((key,1.))
                    if m["name"] in ("LV","RV","LA","RA"):
                        chamber_cols[m["name"]]=key
                elif m["type"]=="Pressure":
                    need(m["name"] in d["ports"],"unregistered external reservoir in closed loop")
                else:
                    need(m["type"] in ("R","RL","Valve","Junction"),"unsupported storage in synthetic audit")
        else:
            for v in d["config"]["network"]:
                dx=v["L"]/v["M"]
                for j in range(v["M"]):
                    # The history area may have the same kind and coordinate;
                    # only the accepted current-area channel contributes volume.
                    key="d"+str(i)+"_"+v["label"]+"_a_"+str(j)
                    need(kinds.get(key)=="area_m2","missing current cell area")
                    match=[r for r in labels if r["channel"]==key]
                    need(len(match)==1 and match[0]["domain"]==str(i) and match[0]["object"]==v["label"]
                         and match[0]["cell"]==str(j) and math.isclose(float(match[0]["x_m"]),(j+.5)*dx,
                         rel_tol=1e-12,abs_tol=dx*1e-12),"wrong native cell geometry")
                    cells.append((key,dx))
        need(cells,"domain without accountable storage")
        inventory[i]=cells
    need(set(chamber_cols)=={"LV","RV","LA","RA"},"missing four-chamber native state")
    def vol(row,i):
        values=[val(row,key)*factor for key,factor in inventory[i]]
        need(min(values)>0.,"nonpositive domain cell/storage volume")
        return math.fsum(values)
    # Phase flow columns are means over their preceding bins, not endpoint
    # values. Their integral is exactly mean times bin width.
    dports={i:["q_d"+str(i)+"_p"+str(j) for j in range(len(d["ports"]))]
            for i,d in enumerate(domains)}
    need(all(kinds.get(k)=="interface_inward_flow_m3_s" for keys in dports.values() for k in keys),
         "missing domain port trace")
    dt=T/N;max_domain=0.;max_global=0.
    initial=[vol(previous[-1],i) for i in inventory]
    before=initial[:]
    for row in last:
        after=[vol(row,i) for i in inventory]
        for i in inventory:
            q=dt*math.fsum(val(row,k) for k in dports[i])
            max_domain=max(max_domain,abs(after[i]-before[i]-q))
        max_global=max(max_global,abs(math.fsum(after)-math.fsum(initial)))
        before=after
    transport={name:dt*sgn*math.fsum(val(r,key) for r in last)
               for name,(key,sgn) in port_columns.items()}
    systolic={}
    for name in ("LV","RV"):
        values=[val(previous[-1],chamber_cols[name])]+[val(r,chamber_cols[name]) for r in last]
        systolic[name]=max(values)-min(values)
    reference=transport["systemic_out"]
    transport_errors={name:abs(v-reference) for name,v in
                      {"systemic_region_in":transport["region1_in"]+transport["region2_in"],
                       "systemic_return":transport["region1_return"]+transport["region2_return"],
                       "pulmonary_out":transport["pulmonary_out"],
                       "pulmonary_distal":transport["pulmonary_distal"],
                       "pulmonary_venous_in":transport["pulmonary_venous_in"],
                       "pulmonary_return":transport["pulmonary_return"],
                       "LV_volume_excursion":systolic["LV"],
                       "RV_volume_excursion":systolic["RV"]}.items()}
    tol=LIMITS["beat_transport_abs_m3"]+LIMITS["beat_transport_rel"]*abs(reference)
    # A closed graph must have no other external volume supply. Check the
    # entire reported history, not only the net value at its final beat.
    _,history=read_csv(root/"periodic_history.csv")
    max_external=max(abs(val(r,"external_inward_m3")) for r in history)
    max_history_drift=max(abs(val(r,"inventory_change_m3")) for r in history)
    checks={"positive_net_transport":min(transport.values())>0,
            "positive_stroke_volume":min(systolic.values())>0,
            "external_zero":max_external<=LIMITS["external_m3"],
            "global_inventory":max(max_global,max_history_drift)<=LIMITS["global_drift_m3"],
            "domain_phase_balance":max_domain<=LIMITS["phase_domain_balance_m3"],
            "closed_loop_transport":max(transport_errors.values())<=tol}
    return {"schema":1,"status":"pass" if all(checks.values()) else "fail",
            "scope":"synthetic four-chamber systemic-pulmonary two-territory periodic qualification; not Mynard reproduction",
            "manifest_sha256":sha(manifest),
            "raw_sha256":{n:sha(root/n) for n in ("periodic.json","complete.json","periodic_labels.csv",
                "periodic_channels.csv","periodic_last.csv","periodic_previous.csv","periodic_history.csv")},
            "base_periodic_audit":base,"checks":checks,"limits":LIMITS,"transport_m3_per_beat":transport,
            "ventricular_volume_excursion_m3":systolic,
            "transport_error_m3":transport_errors,"transport_limit_m3":tol,
            "regional_flow_fraction":[transport["region1_in"]/(transport["region1_in"]+transport["region2_in"]),
                transport["region2_in"]/(transport["region1_in"]+transport["region2_in"])]
                if transport["region1_in"]+transport["region2_in"]>0 else None,
            "max_phase_domain_balance_m3":max_domain,"max_phase_global_drift_m3":max_global,
            "max_history_drift_m3":max_history_drift,"max_external_m3":max_external}

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest",type=pathlib.Path)
    p.add_argument("native_output",type=pathlib.Path)
    p.add_argument("report",type=pathlib.Path)
    a=p.parse_args()
    need(not a.report.exists(),"new audit report path required")
    report=run(a.manifest,a.native_output)
    write_report(a.report,report)
    print(json.dumps(report,indent=2,allow_nan=False))
    sys.exit(0 if report["status"]=="pass" else 1)
