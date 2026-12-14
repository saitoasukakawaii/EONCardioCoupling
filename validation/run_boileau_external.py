#!/usr/bin/env python3
"""Run and independently audit the external-RCR Boileau B2/B3/B4 path.

Uses the versioned EONCardio1D author archive mapper, not digitized plots.
All five fixed-grid levels are new Coupler trajectories. B3 recovery
reuses the exact failed-case inputs, never its partial output. Failed
evidence is retained; fresh cases use the original author mapper.
"""
import argparse
import csv
import hashlib
import json
import math
import pathlib
import shutil
import subprocess
import sys

import numpy as np
import yaml

sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"tools"))
from verify_literature_refinement import LEVELS, audit as refine, write_report, sha256

FACTORS={"space_coarse":(4,1),"space_medium":(2,1),"fine":(1,1),
         "time_coarse":(1,4),"time_medium":(1,2)}
N_FINE_STEPS=32000
SAMPLES=1000
SOURCE_REVISIONS={"cardio0d":"01d285332ca03dda19558f3aeb7b230e3ce13f57",
                  "cardio1d":"bdcadfe75d8cf5201c5008143ec2ad5d664f0e71"}
DOI="10.6084/m9.figshare.1586944.v1"


def need(ok,message):
    if not ok:raise ValueError(message)


def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
    return h.hexdigest()


def bind(p,root):
    return {"file":p.relative_to(root).as_posix(),"sha256":digest(p)}


def dump(p,obj):
    p.write_text(json.dumps(obj,indent=2,sort_keys=True,allow_nan=False)+"\n",encoding="utf-8")


def checked_revision(repo):
    return subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip()


def prepare_reference(author,benchmark,sites,root,mapper):
    T=mapper.PERIOD[benchmark]
    selected=[("mid","")] if benchmark<4 else [("aorta_mid","_AortaMid"),("iliac_mid","_IliacMid")]
    available={s["name"]:s for s in sites}
    curves=[];members=[]
    for site,suffix in selected:
        need(site in available,"missing registered physical observation site")
        name="NumData/FVM"+suffix+".txt"
        a=author.arr(benchmark,name,5 if benchmark<4 else 4)
        lo,hi=mapper.cycle(a,T)
        # The original multibeat trajectory must bracket both endpoints.
        # Endpoint interpolation is allowed only inside actual source coverage.
        need(a[0,0]<=lo<hi<=a[-1,0],"reference has no bracketed full beat")
        t=np.unique(np.concatenate(([lo],a[(a[:,0]>lo)&(a[:,0]<hi),0],[hi])))
        phase=t-lo;phase[0]=0.;phase[-1]=T
        curves.append((site,phase,np.interp(t,a[:,0],a[:,1])*1e3,
                      np.interp(t,a[:,0],a[:,2])*1e-6))
        members.append(dict(author.receipt(benchmark,name),site=site,phase_origin_s=lo,
                            period_s=T,pressure_source_unit="kPa",flow_source_unit="mL/s",
                            location_m=available[site]["location_m"]))
    grid=np.unique(np.concatenate([c[1] for c in curves]))
    columns=["phase_s"];values=[grid];channels=[]
    for site,t,p,q in curves:
        for name,kind,value,unit,limit_frac in (
                (site+"_P","pressure",p,"Pa",.01),(site+"_Q","flow",q,"m3/s",.02)):
            scale=float(np.max(np.abs(value)))
            need(math.isfinite(scale) and scale>0,"degenerate author waveform")
            tol=limit_frac*scale
            limits={"rmse_si":tol}
            if kind=="flow":limits["integral_error_si_s"]=tol*T
            r={"min_order":.5,"max_fine_medium_rmse_si":tol,
               "roundoff_rmse_si":1e-8 if kind=="pressure" else 1e-15}
            columns.append(name);values.append(np.interp(grid,t,value))
            channels.append({"name":name,"kind":kind,
                "site":available[site]["vessel"]+" at x="+str(available[site]["location_m"])+" m",
                "reference":{"column":name,"unit":unit},
                "simulation":{"column":name,"unit":unit},
                "reference_limits":limits,"refinement_limits":{"space":r,"time":r}})
    path=root/"reference.csv"
    np.savetxt(path,np.column_stack(values),delimiter=",",header=",".join(columns),comments="",fmt="%.17g")
    dump(root/"reference_mapping.json",{"source_members":members,"source_archive_sha256":author.hash,
        "reference_sha256":digest(path),"scope":"full author FVM beat, endpoints bracketed by original data; no fitted phase"})
    return channels


def prepare(author_dir,root,benchmark,mapper,source_revisions,exe_hash):
    need(not root.exists(),"new case archive required")
    root.mkdir(parents=True)
    source=json.loads((author_dir/"derived.provenance.json").read_text())
    need(source["all_text_members_match_wiley"] is True
         and source["derived_sha256"]==digest(author_dir/"derived.zip")
         and source["source_receipt_sha256"]==digest(author_dir/"receipt.json"),
         "publisher/Wiley mapping provenance mismatch")
    for name in ("receipt.json","derived.provenance.json","metadata.json"):
        shutil.copyfile(author_dir/name,root/("author-"+name))
    author=mapper.Archive(author_dir/"derived.zip")
    cfg,loads,sites=mapper.network(author,benchmark)
    need(all(l["Rp"]>0 and l["Rd"]>0 and l["C"]>0 for l in loads),
         "only positive RCR loads supported")
    channels=prepare_reference(author,benchmark,sites,root,mapper)
    fine_cells={v["label"]:4*max(2,math.ceil(v["L"]/.016)) for v in cfg["network"]}
    plan={"schema":1,"benchmark":benchmark,"reference_doi":DOI,"source_revisions":source_revisions,
          "executable_sha256":exe_hash,"period_s":mapper.PERIOD[benchmark],
          "reference_sha256":digest(root/"reference.csv"),"reference_mapping_sha256":digest(root/"reference_mapping.json"),
          "author_provenance_sha256":digest(root/"author-derived.provenance.json"),
          "channels":channels,"levels":{}}
    for level in LEVELS:
        sf,tf=FACTORS[level]
        p=root/"inputs"/level
        mapper.prepare(author,benchmark,p,.004)
        cfg=yaml.safe_load((p/"network.yaml").read_text())
        case=yaml.safe_load((p/"case.yaml").read_text())
        for v in cfg["network"]:v["M"]=fine_cells[v["label"]]//sf
        case["samples_per_cycle"]=SAMPLES
        case["coupling_steps_per_cycle"]=N_FINE_STEPS//tf
        (p/"network.yaml").write_text(yaml.safe_dump(cfg,sort_keys=False))
        (p/"case.yaml").write_text(yaml.safe_dump(case,sort_keys=False))
        mapping=json.loads((p/"mapping.json").read_text())
        mapping["cells"]=sum(v["M"] for v in cfg["network"])
        mapping["mesh_scale"]=sf
        mapping["generated_inputs"]={n:digest(p/n) for n in ("case.yaml","network.yaml","inflow.dat")}
        mapping["dx_target_m"]=None
        mapping["publisher_verified"]=True
        dump(p/"mapping.json",mapping)
        effective={"case":case,"network":cfg,"inflow_sha256":digest(p/"inflow.dat"),
                   "mapping_sha256":digest(p/"mapping.json"),"source_revisions":source_revisions,
                   "executable_sha256":exe_hash}
        dump(p/"effective.json",effective)
        plan["levels"][level]={"mesh_scale":sf,"dt_s":plan["period_s"]/case["coupling_steps_per_cycle"],
            "effective_sha256":digest(p/"effective.json"),
            "mapping_sha256":digest(p/"mapping.json"),"input_sha256":mapping["generated_inputs"]}
    dump(root/"plan.json",plan)
    return plan


def grid_and_mass(input_dir,out):
    """Rebuild actual geometry, indexed steps, SI RCR and native mass ledger."""
    spec=yaml.safe_load((input_dir/"case.yaml").read_text())
    cfg=yaml.safe_load((input_dir/"network.yaml").read_text())
    T=cfg["solver"]["Period"];steps=spec["coupling_steps_per_cycle"]
    vessels={v["label"]:v for v in cfg["network"]}
    actual={}
    with (out/"mesh.csv").open(newline="") as f:
        reader=csv.DictReader(f)
        need(reader.fieldnames==["vessel","cell","x_m"],"native mesh schema")
        for r in reader:
            key=r["vessel"];j=int(r["cell"]);x=float(r["x_m"])
            need(key in vessels and math.isfinite(x),"unknown or nonfinite cell")
            row=actual.setdefault(key,[])
            need(j==len(row),"noncanonical native cell order");row.append(x)
    need(set(actual)==set(vessels),"missing native vessel")
    for key,v in vessels.items():
        x=actual[key];dx=v["L"]/v["M"]
        need(len(x)==v["M"] and all(math.isclose(z,(j+.5)*dx,rel_tol=1e-12,abs_tol=dx*1e-12)
            for j,z in enumerate(x)),"actual native cells differ from registered geometry")
    loads={l["node"]:l for l in spec["loads"]}
    base="cycle,window,t0_s,t1_s,cfl_dt_s,requested_in_m3,actual_in_m3,v1_before_m3,v1_after_m3".split(",")
    kinds=("pressure_pa","pc_before_pa","pc_after_pa","v0_delta_m3","external_m3","q0_m3","q1_m3")
    maxima={"inlet_m3":0.,"native_mass_m3":0.,"junction_m3":0.,"rcr_pressure_pa":0.,
            "rcr_port_m3":0.,"rcr_distal_m3":0.,"rcr_storage_m3":0.,"global_mass_m3":0.}
    limits={"inlet_m3":2e-15,"native_mass_m3":2e-13,"junction_m3":2e-14,"rcr_pressure_pa":1e-3,
            "rcr_port_m3":2e-13,"rcr_distal_m3":2e-13,"rcr_storage_m3":2e-13,"global_mass_m3":1e-12}
    def measure(k,v):
        need(math.isfinite(v),"nonfinite independent residual");maxima[k]=max(maxima[k],abs(v))
    prev_t=0.;prev_v=None;prev_pc={n:l["Pc_initial"] for n,l in loads.items()}
    global_sum=0.;min_cfl_margin=math.inf
    inlet=np.loadtxt(input_dir/"inflow.dat",ndmin=2)
    with (out/"coupling_windows.csv").open(newline="") as f:
        reader=csv.DictReader(f)
        need(reader.fieldnames is not None and reader.fieldnames[:len(base)]==base,"native window schema")
        tail=reader.fieldnames[len(base):]
        order=[int(k.rsplit("_",1)[1]) for k in tail[::len(kinds)]]
        need(set(order)==set(loads) and len(order)==len(loads)
             and tail==[f"{k}_{n}" for n in order for k in kinds],"native load identity")
        for b in range(1,spec["cycles"]+1):
            for j in range(1,steps+1):
                r=next(reader,None)
                need(r is not None and None not in r and None not in r.values()
                     and (r["cycle"],r["window"])==(str(b),str(j)),"incomplete native time grid")
                d={k:float(v) for k,v in r.items()}
                need(all(math.isfinite(v) for v in d.values()),"nonfinite native evidence")
                t0,t1=d["t0_s"],d["t1_s"];h=t1-t0
                target=T*((b-1)+j/steps)
                need(t0==prev_t and h>0 and abs(t1-target)<=16*math.ulp(target)
                     and h<=.75*d["cfl_dt_s"],"fixed time grid/CFL violation")
                min_cfl_margin=min(min_cfl_margin,d["cfl_dt_s"]/h)
                if prev_v is not None:need(d["v1_before_m3"]==prev_v,"native volume history discontinuity")
                need(min(d["v1_before_m3"],d["v1_after_m3"])>0,"nonpositive native inventory")
                q=float(np.interp(math.fmod(t0+.5*h,T),inlet[:,0],inlet[:,1]))
                measure("inlet_m3",d["actual_in_m3"]-q*h)
                measure("inlet_m3",d["requested_in_m3"]-q*h)
                native=d["v1_after_m3"]-d["v1_before_m3"]-d["actual_in_m3"]
                combined=d["v1_after_m3"]-d["v1_before_m3"]-d["actual_in_m3"]
                for n,l in loads.items():
                    p,old,new,delta,ext,q0,q1=(d[f"{k}_{n}"] for k in kinds)
                    need(abs(old-prev_pc[n])<=1e-10,"RCR pressure history discontinuity")
                    C,Rp,Rd,Pout=l["C"],l["Rp"],l["Rd"],l["Pout"]
                    pc=(C*old+h*(p/Rp+Pout/Rd))/(C+h*(1/Rp+1/Rd))
                    measure("rcr_pressure_pa",new-pc)
                    measure("rcr_port_m3",q0-h*(p-new)/Rp)
                    measure("rcr_distal_m3",ext+h*(new-Pout)/Rd)
                    measure("rcr_storage_m3",delta-C*(new-old))
                    measure("rcr_storage_m3",delta-q0-ext)
                    measure("junction_m3",q0+q1)
                    native-=q1;combined+=delta-ext;prev_pc[n]=new
                measure("native_mass_m3",native)
                global_sum+=combined;measure("global_mass_m3",global_sum)
                prev_t=t1;prev_v=d["v1_after_m3"]
        need(next(reader,None) is None,"extra native accepted windows")
    result={"status":"pass" if all(maxima[k]<=limits[k] for k in limits) else "fail",
            "limits":limits,"maxima":maxima,"accepted_steps":steps*spec["cycles"],
            "nominal_dt_s":T/steps,"min_cfl_margin":min_cfl_margin,
            "mesh_sha256":digest(out/"mesh.csv"),"windows_sha256":digest(out/"coupling_windows.csv"),
            "scope":"actual fixed one-FV-step trace and independent 0D BE recurrence"}
    write_report(out/"grid_mass_audit.json",result)
    return result


def assemble(root,plan):
    T=plan["period_s"]
    suite={"schema":2,"case_id":"boileau2015-external-rcr-b"+str(plan["benchmark"]),
           "reference_doi":DOI,"solver_revision":plan["source_revisions"]["coupling"],
           "source_revisions":plan["source_revisions"],"period_s":T,
           "invariant_configuration":bind(root/"plan.json",root),
           "reference":dict(bind(root/"reference.csv",root),source="author FVM full beat; reference_mapping.json",
                            time_column="phase_s",time_unit="s",phase_origin_s=0),
           "channels":plan["channels"],"runs":{}}
    for level in LEVELS:
        p=root/"inputs"/level;out=root/"runs"/level
        cfg=yaml.safe_load((p/"case.yaml").read_text())
        d=np.genfromtxt(out/"waveforms.csv",delimiter=",",names=True,deletechars="")
        rows=d[-(SAMPLES+1):]
        names=[ch["name"] for ch in plan["channels"]]
        need(np.all(rows["cycle"]==cfg["cycles"]) and len(rows)==SAMPLES+1,"incomplete final native beat")
        phase=rows["phase_s"].copy()
        need(abs(phase[0])<=1e-12 and abs(phase[-1]-T)<=1e-12,"native reference coverage")
        phase[0]=0.;phase[-1]=T
        path=out/"comparison.csv"
        np.savetxt(path,np.column_stack([phase]+[rows[n] for n in names]),delimiter=",",
                   header="phase_s,"+",".join(names),comments="",fmt="%.17g")
        suite["runs"][level]=dict(bind(path,root),source="actual Coupler external RCR "+level,
            time_column="phase_s",time_unit="s",phase_origin_s=0,
            mesh_scale=plan["levels"][level]["mesh_scale"],dt_s=plan["levels"][level]["dt_s"],
            native_evidence={"effective_configuration":bind(p/"effective.json",root),
                "mesh":bind(out/"mesh.csv",root),"execution_log":bind(root/"runs"/(level+".log"),root),
                "exit_code":0})
    dump(root/"suite.json",suite)
    report=refine(root/"suite.json",root/"literature_audit.json")
    write_report(root/"literature_audit.json",report)
    return report


def run(args):
    upstream=args.upstream.resolve()
    sys.path.insert(0,str(upstream/"validation"/"literature"))
    import prepare_boileau as mapper
    import audit_boileau as paper
    revisions=dict(SOURCE_REVISIONS,coupling=checked_revision(pathlib.Path(__file__).resolve().parents[1]))
    need(checked_revision(upstream)==revisions["cardio1d"]
         and checked_revision(args.cardio0d)==revisions["cardio0d"],"unregistered native revisions")
    root=args.output.resolve()
    exe=args.executable.resolve(strict=True)
    if args.retry_b3_archive is not None:
        need(args.benchmark==3 and args.author is None,"recovery is only for the failed B3 archive")
        from prepare_boileau_b3_retry import prepare_retry
        plan=prepare_retry(args.retry_b3_archive.resolve(strict=True),root,revisions,digest(exe))
    else:
        need(args.author is not None,"original author directory required for a fresh campaign")
        plan=prepare(args.author.resolve(),root,args.benchmark,mapper,revisions,digest(exe))
    (root/"runs").mkdir()
    statuses={}
    for level in LEVELS:
        p=root/"inputs"/level;out=root/"runs"/level
        log=root/"runs"/(level+".log")
        status={"solver_exit":None,"grid_status":"not-run","paper_status":"not-run"}
        try:
            need(digest(exe)==plan["executable_sha256"] and digest(p/"effective.json")==plan["levels"][level]["effective_sha256"]
                 and all(digest(p/k)==v for k,v in plan["levels"][level]["input_sha256"].items()),
                 "registered run inputs changed")
            with log.open("xb") as stream:
                result=subprocess.run([str(exe),str(p/"case.yaml"),str(out)],
                    stdout=stream,stderr=subprocess.STDOUT,check=False,timeout=args.timeout)
            status["solver_exit"]=result.returncode
            need(result.returncode==0,"native calculation failed")
            grid=grid_and_mass(p,out);status["grid_status"]=grid["status"]
            report=paper.native(p,out)
            write_report(out/"paper_audit.json",report)
            status["paper_status"]="pass" if report["pass"] else "fail"
        except (ValueError,KeyError,TypeError,OSError,subprocess.TimeoutExpired) as ex:
            status["error"]=str(ex)
        statuses[level]=status
        dump(root/"run_status.json",statuses)
        print(level,json.dumps(status),flush=True)
    summary={"schema":1,"benchmark":args.benchmark,"scope":"new external native 0D RCR/Coupler validation",
             "plan_sha256":digest(root/"plan.json"),"runs":statuses,"status":"fail"}
    if all(s["solver_exit"]==0 and s["grid_status"]=="pass" and s["paper_status"]!="not-run" for s in statuses.values()):
        try:
            audit=assemble(root,plan)
            summary["literature_audit_sha256"]=digest(root/"literature_audit.json")
            if audit["status"]=="pass" and all(s["paper_status"]=="pass" for s in statuses.values()):
                summary["status"]="pass"
        except (ValueError,KeyError,TypeError,OSError) as ex:
            summary["assembly_error"]=str(ex)
    dump(root/"qualification.json",summary)
    print(json.dumps(summary,indent=2),flush=True)
    return 0 if summary["status"]=="pass" else 1


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--upstream",required=True,type=pathlib.Path)
    p.add_argument("--cardio0d",required=True,type=pathlib.Path)
    source=p.add_mutually_exclusive_group(required=True)
    source.add_argument("--author",type=pathlib.Path)
    source.add_argument("--retry-b3-archive",type=pathlib.Path)
    p.add_argument("--benchmark",required=True,type=int,choices=(2,3,4))
    p.add_argument("--executable",required=True,type=pathlib.Path)
    p.add_argument("--output",required=True,type=pathlib.Path)
    p.add_argument("--timeout",type=int,default=1200)
    args=p.parse_args();need(args.timeout>0,"positive timeout required")
    sys.exit(run(args))
