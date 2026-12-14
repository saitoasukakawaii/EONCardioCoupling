#!/usr/bin/env python3
"""Manufactured end-to-end orchestration test; no native solver execution."""
import csv
import json
import pathlib
import subprocess
import tempfile
import sys

sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"tools"))
from run_literature_batch import prepare,run_batch,canonical,digest_file
from qualify_literature_batch import assemble,protocol
from run_literature_batch import load_plan
from verify_native_discretization import WINDOW_HEADER

PHASES=4
CYCLES=2

def write_csv(path,header,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(header);w.writerows(rows)

def shape(i):
    return [0,1,2,1,0][i]

def fake(command,**kwargs):
    cfg=json.loads(pathlib.Path(command[1]).read_bytes())
    out=pathlib.Path(command[2]);out.mkdir()
    n=cfg["domains"][1]["config"]["network"][0]["M"]
    h=cfg["settings"]["macro_dt_s"]
    windows=round(1/PHASES/h)
    sf,tf=8/n,16*h
    error=.01*(sf**2+tf**2)
    channels=[["p_j","interface_pressure_pa",1,"j"],
              ["q_d0_p0","interface_inward_flow_m3_s",1,"j"],
              ["q_d1_p0","interface_inward_flow_m3_s",1,"j"]]
    labels=[["p_j","","j","",""],["q_d0_p0",0,"j / port 0","",""],["q_d1_p0",1,"j / port 0","",""]]
    for kind,quantity in (("a","area_m2"),("q","flow_m3_s"),("p","pressure_pa")):
        for j in range(n):
            name=f"d1_a_{kind}_{j}"
            channels.append([name,quantity,1,""])
            labels.append([name,1,"a",j,(j+.5)/n])
    write_csv(out/"periodic_channels.csv",["channel","kind","abs_tol","junction"],channels)
    write_csv(out/"periodic_labels.csv",["channel","domain","object","cell","x_m"],labels)
    beat=[]
    for i in range(1,PHASES+1):
        p=10+shape(i)+error
        q=(1+shape(i)+error)*1e-6
        beat.append([i/PHASES,p,-q,q]+[1.]*n+[q]*n+[p]*n)
    for file in ("periodic_previous.csv","periodic_last.csv"):
        write_csv(out/file,["phase_s"]+[c[0] for c in channels],beat)
    steps=PHASES*windows
    rows=[]
    for b in range(1,CYCLES+1):
        for p in range(1,PHASES+1):
            for w in range(1,windows+1):
                t0=b-1+(p-1)/PHASES+(w-1)*h
                for d,kind in ((0,"0d"),(1,"1d")):
                    rows.append([b,p,w,t0,t0+h,0,d,kind,1])
    write_csv(out/"periodic_windows.csv",WINDOW_HEADER,rows)
    write_csv(out/"periodic_history.csv",
        ["cycle","stable_cycles","worst_scaled_error","worst_phase","worst_channel",
         "accepted_steps","rejected_steps","inventory_change_m3","external_inward_m3","global_budget_m3"],
        [[1,0,"","","",steps,0,0,0,0],[2,1,0,1,"p_j",2*steps,0,0,0,0]])
    (out/"complete.json").write_bytes(canonical({"status":"completed","mode":"periodic","converged":True}))
    (out/"periodic.json").write_bytes(canonical({"converged":True,"cycles":2,
        "stable_cycles":1,"required_stable_cycles":1,"max_cycles":4,"period_s":1.,
        "phases":PHASES,"relative":0.,"worst_scaled_error":0.,"worst_phase":0,"worst_channel":0,
        "accepted_steps":2*steps,"rejected_steps":0,"inventory_change_m3":0.,
        "external_inward_m3":0.,"global_budget_m3":0.,"previous_available":True}))
    kwargs["stdout"].write(b"manufactured orchestration output, not native simulation\n")
    return subprocess.CompletedProcess(command,0)

def register(root,case,exe,pressure_limit):
    d=root/case;d.mkdir()
    fine={"version":1,"settings":{"hr":60.,"macro_dt_s":1/16,"max_0d_dt_s":1/16,
          "periodic":{"phases":PHASES,"max_cycles":4,"consecutive":1}},
          "domains":[{"dimension":"0d","config":{}},
                     {"dimension":"1d","config":{"network":[{"label":"a","M":8,"L":1.}]}}],
          "junctions":[]}
    (d/"fine.json").write_bytes(canonical(fine))
    write_csv(d/"reference.csv",["time","P","Q"],
              [[i/PHASES,10+shape(i),(1+shape(i))*1e-6] for i in range(PHASES+1)])
    observations=[]
    for name,kind,col,unit,factor in (("p","pressure","P","Pa",1.),("q","flow","Q","m3/s",1e-6)):
        lim={"min_order":1.99,"max_fine_medium_rmse_si":.031*factor,"roundoff_rmse_si":1e-12*factor}
        reference_limits={"rmse_si":pressure_limit if kind=="pressure" else .021*factor}
        if kind=="flow":reference_limits["integral_error_si_s"]=.021*factor
        observations.append({"name":name,"kind":kind,"domain":1,"object":"a","site":"manufactured midpoint",
            "x_m":.5,"reference":{"column":col,"unit":unit},"simulation_sign":1,
            "reference_limits":reference_limits,"refinement_limits":{"space":lim,"time":lim}})
    (d/"protocol.json").write_bytes(canonical({"schema":1,"period_s":1.,"source_build":"manufactured fake only",
        "reference":{"source":"manufactured waveform","time_column":"time","time_unit":"s","phase_origin_s":0},
        "observations":observations}))
    spec={"schema":1,"case_id":case,"reference_doi":"synthetic:not-published",
          "source_revisions":{"coupling":"a"*40,"cardio0d":"b"*40,"cardio1d":"c"*40},
          "executable_sha256":digest_file(exe),"space_ratio":2,"time_ratio":2,"inputs":{}}
    for role,name in (("fine_configuration","fine.json"),("reference","reference.csv"),("protocol","protocol.json")):
        spec["inputs"][role]={"file":name,"sha256":digest_file(d/name)}
    (d/"spec.json").write_bytes(canonical(spec))
    archive=d/"archive";prepare(d/"spec.json",archive)
    plan,_=load_plan(archive);protocol(plan,archive)
    run_batch(archive,exe,5,fake)
    return archive

def rejects(fn):
    try:fn()
    except ValueError:return
    raise AssertionError("invalid archive accepted")

def main():
    with tempfile.TemporaryDirectory() as tmp:
        root=pathlib.Path(tmp)
        exe=root/"fake";exe.write_bytes(b"manufactured, never executed")
        archive=register(root,"pass",exe,.021)
        bundle=root/"qualified"
        result=assemble(archive,bundle)
        assert result["status"]=="pass"
        audit=json.loads((bundle/"literature_audit.json").read_bytes())
        assert audit["schema"]==2 and all(abs(a["apparent_order"]-2)<1e-8
            for c in audit["channels"].values() for a in c["refinement"].values())
        assert result["literature_audit_sha256"]==digest_file(bundle/"literature_audit.json")
        rejects(lambda:assemble(archive,bundle))
        rejects(lambda:assemble(archive,archive/"illegal"))
        # Receipt-bound raw output corruption must fail before comparison.
        path=archive/"runs"/"fine"/"native"/"periodic_windows.csv"
        old=path.read_bytes();path.write_bytes(old+b"corrupt\n")
        rejects(lambda:assemble(archive,root/"tampered"))
        assert not (root/"tampered").exists()
        path.write_bytes(old)
        # A predeclared stricter reference limit yields a preserved fail bundle.
        fail=register(root,"fail",exe,.001)
        assert assemble(fail,root/"failed")["status"]=="fail"
        assert (root/"failed"/"literature_audit.json").is_file()
        print("manufactured full batch: actual grid + conservation + observations + schema 2 pass/fail + tamper rejection")
if __name__=="__main__":main()
