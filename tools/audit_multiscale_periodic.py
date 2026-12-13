#!/usr/bin/env python3
"""Independent phase-matched audit of arbitrary compiled native mixed graphs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

def need(ok, message):
    if not ok:
        raise ValueError(message)

def read_csv(path):
    with path.open(newline="", encoding="utf-8") as f:
        r=csv.DictReader(f)
        need(r.fieldnames and len(r.fieldnames)==len(set(r.fieldnames)),"duplicate or missing CSV columns")
        rows=list(r)
    need(rows and all(None not in row and all(v is not None for v in row.values()) for row in rows),"invalid CSV row")
    return r.fieldnames,rows

def audit(root, expect=None):
    m=json.loads((root/"periodic.json").read_text(encoding="utf-8"))
    complete=json.loads((root/"complete.json").read_text(encoding="utf-8"))
    need(complete=={"status":"completed","mode":"periodic","converged":m["converged"]},"inconsistent receipt")
    need(type(m["converged"]) is bool,"invalid convergence flag")
    need(1<=m["cycles"]<=m["max_cycles"] and m["required_stable_cycles"]>0,"invalid cycle accounting")
    need(m["previous_available"]==(m["cycles"]>=2),"invalid previous-beat availability")
    if expect is not None:need(m["converged"]==expect,"unexpected convergence result")
    if m["converged"]:
        need(m["stable_cycles"]>=m["required_stable_cycles"] and m["cycles"]>=2,"false convergence receipt")
    else:need(m["cycles"]==m["max_cycles"] and m["stable_cycles"]<m["required_stable_cycles"],"premature termination")
    budget=m["inventory_change_m3"]-m["external_inward_m3"]
    need(all(math.isfinite(m[k]) for k in ("relative","period_s","inventory_change_m3","external_inward_m3","global_budget_m3")),"nonfinite receipt")
    need(m["period_s"]>0 and 0<=m["relative"]<=.1,"invalid period or scale")
    need(abs(budget-m["global_budget_m3"])<1e-16 and abs(budget)<1e-9,"global inventory failed")
    names,info=read_csv(root/"periodic_channels.csv")
    need(names==["channel","kind","abs_tol","junction"],"unexpected channel schema")
    channel=[r["channel"] for r in info];tol=[float(r["abs_tol"]) for r in info]
    need(len(channel)==len(set(channel)) and all(math.isfinite(x) and x>0 for x in tol),"invalid channel metadata")
    groups={}
    for i,r in enumerate(info):
        if r["kind"]=="interface_inward_flow_m3_s":
            need(bool(r["junction"]),"missing interface label")
            groups.setdefault(r["junction"],[]).append(i)
    need(groups and all(len(v)>=2 for v in groups.values()),"invalid junction mapping")
    pressure={r["junction"] for r in info if r["kind"]=="interface_pressure_pa"}
    need(pressure==set(groups),"pressure/flow junction mismatch")
    max_mass=0.
    def read(name):
        nonlocal max_mass
        columns,rows=read_csv(root/name)
        need(columns==["phase_s"]+channel and len(rows)==m["phases"],"phase/channel shape mismatch")
        data=[]
        for k,row in enumerate(rows,1):
            phase=float(row["phase_s"])
            need(math.isfinite(phase) and abs(phase-m["period_s"]*k/m["phases"])<1e-12,"phase grid mismatch")
            x=[float(row[c]) for c in channel]
            need(all(math.isfinite(v) for v in x),"nonfinite periodic field")
            for ids in groups.values():
                max_mass=max(max_mass,abs(math.fsum(x[i] for i in ids)))
            for i,meta in enumerate(info):
                if meta["kind"]=="area_m2":need(x[i]>0,"nonpositive area")
            data.append(x)
        return data
    last=read("periodic_last.csv")
    worst=None;worst_name=None;worst_phase=None
    if m["previous_available"]:
        previous=read("periodic_previous.csv")
        worst=0.;worst_name=channel[0];worst_phase=1
        for k,(a,b) in enumerate(zip(previous,last),1):
            for i,(x,y,t) in enumerate(zip(a,b,tol)):
                error=abs(x-y)/(t+m["relative"]*max(abs(x),abs(y)))
                if error>worst:worst=error;worst_name=channel[i];worst_phase=k
        need(math.isfinite(m["worst_scaled_error"]) and abs(worst-m["worst_scaled_error"])<=1e-11*max(1.,worst),"independently reconstructed error differs")
        if m["converged"]:need(worst<=1.,"converged flag contradicts waveform")
    else:need(m["worst_scaled_error"] is None and m["stable_cycles"]==0 and not m["converged"],"first beat incorrectly reported converged")
    _,labels=read_csv(root/"periodic_labels.csv")
    need([r["channel"] for r in labels]==channel and all(r["object"] for r in labels),"invalid native label map")
    for r in labels:
        if r["cell"]!="":
            need(int(r["cell"])>=0 and math.isfinite(float(r["x_m"])),"invalid cell coordinate")
    _,history=read_csv(root/"periodic_history.csv")
    need(len(history)==m["cycles"],"incomplete convergence history")
    stable=0;steps=0;rejected=0
    for k,r in enumerate(history,1):
        need(int(r["cycle"])==k,"history cycle order")
        current_steps,current_rejected=int(r["accepted_steps"]),int(r["rejected_steps"])
        need(current_steps>steps and current_rejected>=rejected,"invalid history step counters")
        steps,rejected=current_steps,current_rejected
        a,b,c=(float(r[key]) for key in ("inventory_change_m3","external_inward_m3","global_budget_m3"))
        need(all(math.isfinite(v) for v in (a,b,c)) and abs(a-b-c)<1e-16 and abs(c)<1e-9,"history mass budget")
        if k==1:
            need(not r["worst_scaled_error"] and not r["worst_channel"] and not r["worst_phase"],"first beat compared")
        else:
            error=float(r["worst_scaled_error"])
            need(math.isfinite(error) and error>=0 and r["worst_channel"] in channel and 1<=int(r["worst_phase"])<=m["phases"],"invalid history error")
            stable=stable+1 if error<=1. else 0
        need(int(r["stable_cycles"])==stable,"inconsistent history stable count")
        need(stable<m["required_stable_cycles"] or k==m["cycles"],"continued beyond convergence")
    need(stable==m["stable_cycles"] and steps==m["accepted_steps"] and rejected==m["rejected_steps"],"history summary mismatch")
    need(abs(float(history[-1]["global_budget_m3"])-budget)<1e-16,"history final budget mismatch")
    if worst is not None:
        need(abs(float(history[-1]["worst_scaled_error"])-worst)<=1e-11*max(1.,worst),"history final error mismatch")
    need(max_mass<1e-10,"phase-average interface flow conservation failed")
    return {"status":"pass","converged":m["converged"],"cycles":m["cycles"],"phases":m["phases"],"channels":len(channel),
            "max_scaled_error":worst,"worst_channel":worst_name,"worst_phase_index":worst_phase,
            "max_bin_flow_imbalance_m3_s":max_mass,"global_budget_m3":budget,
            "last_sha256":hashlib.sha256((root/"periodic_last.csv").read_bytes()).hexdigest()}

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("output",type=Path)
    ap.add_argument("--expect",choices=["converged","not-converged"])
    args=ap.parse_args()
    expected=None if args.expect is None else args.expect=="converged"
    print(json.dumps(audit(args.output,expected),indent=2,allow_nan=False))
