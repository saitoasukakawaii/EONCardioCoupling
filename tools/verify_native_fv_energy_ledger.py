#!/usr/bin/env python3
"""Independent contraction of captured native FV mass/momentum fluxes (SI)."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

from fv_energy_math import cell, pressure, self_test

HEADER="mode,k,i,t0,t1,dx,rho,ref,beta,offset,cf,a0,q0,a1,q1,pred_a,pred_q,fa_l,fq_l,fa_r,fq_r,rhs_a,rhs_q,p_l,area_l,p_r,area_r,in_l,in_r,work_l,work_r,zero_l,zero_r".split(",")
CELLS,WINDOWS=4,8
LIMITS={"coefficient":1e-8,"area_update_m2":1e-15,"flow_update_m3_s":1e-14,
        "area_rhs_m2_s":1e-12,"momentum_rhs_m3_s2":1e-11,
        "cell_energy_j":1e-12,"window_energy_j":4e-12,
        "boundary_pressure_pa":1e-5,"boundary_momentum_flux_m4_s2":1e-12,
        "boundary_volume_m3":2e-15,"junction_volume_m3":1e-15,
        "pressure_work_j":2e-12,"window_decomposition_j":5e-12}


def audit(data):
    reader=csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames!=HEADER:
        raise ValueError("invalid FV ledger header")
    rows=list(reader)
    if len(rows)!=2*WINDOWS*CELLS:
        raise ValueError("incomplete FV ledger")
    maxima=dict.fromkeys(LIMITS,0.)
    summary={}
    def measure(key,v):
        if not math.isfinite(v):
            raise ValueError("nonfinite residual")
        maxima[key]=max(maxima[key],abs(v))
    for mode_index,mode in enumerate(("artery","vein")):
        venous=mode=="vein"
        ref=math.pi*(.005 if venous else .003)**2
        beta=(70000./9.*(.0005/.005)**3 if venous else 700000.*.0003/(.75*.003))
        offset=0. if venous else 10000.
        cf=-2*11*math.pi*.004/1060.
        previous=None
        end=0.
        totals={k:[] for k in ("storage_change_j","boundary_contraction_j","interior_contraction_j",
            "source_contraction_j","sampled_friction_dissipation_j","boundary_pressure_work_j",
            "boundary_kinetic_transport_j","flux_reconstruction_defect_j","source_quadrature_difference_j")}
        nonzero=False
        for k in range(WINDOWS):
            group=[]
            for i in range(CELLS):
                row=rows[(mode_index*WINDOWS+k)*CELLS+i]
                if None in row or any(x is None for x in row.values()) or (row["mode"],row["k"],row["i"])!=(mode,str(k),str(i)):
                    raise ValueError("invalid FV row shape or order")
                x={name:float(row[name]) for name in HEADER[3:]}
                if not all(math.isfinite(v) for v in x.values()) or min(x["a0"],x["a1"],x["pred_a"],x["area_l"],x["area_r"])<=0:
                    raise ValueError("invalid FV cell/face/predictor")
                if previous is not None and (x["a0"],x["q0"])!=(previous[i]["a1"],previous[i]["q1"]):
                    raise ValueError("noncontinuous accepted cell history")
                for field,expected in (("dx",.025),("rho",1060.),("ref",ref),("beta",beta),("offset",offset),("cf",cf)):
                    measure("coefficient",x[field]-expected)
                group.append(x)
            a=group[0]
            shared=("t0","t1","dx","rho","ref","beta","offset","cf","p_l","p_r","area_l","area_r","in_l","in_r","work_l","work_r","zero_l","zero_r")
            if any(x[name]!=a[name] for x in group for name in shared):
                raise ValueError("inconsistent window receipt")
            dt=a["t1"]-a["t0"]
            if a["t0"]!=end or not 0.<dt<=.0001+1e-15:
                raise ValueError("noncontinuous FV step grid")
            end=a["t1"]
            dx,rho=a["dx"],a["rho"]
            rec=[]
            sampled=[]
            for i,x in enumerate(group):
                if i and (x["fa_l"],x["fq_l"])!=(group[i-1]["fa_r"],group[i-1]["fq_r"]):
                    raise ValueError("interior face flux discontinuity")
                u=x["pred_q"]/x["pred_a"]
                s=cf*u
                r=cell(dt,dx,rho,ref,beta,offset,venous,x["a0"],x["q0"],x["a1"],x["q1"],
                    x["fa_l"],x["fq_l"],x["fa_r"],x["fq_r"],s)
                measure("area_rhs_m2_s",x["rhs_a"]-(x["fa_l"]-x["fa_r"])/dx)
                measure("momentum_rhs_m3_s2",x["rhs_q"]-((x["fq_l"]-x["fq_r"])/dx+s))
                measure("area_update_m2",r["area_residual"])
                measure("flow_update_m3_s",r["flow_residual"])
                measure("cell_energy_j",r["energy_residual"])
                rec.append(r)
                sampled.append(-dt*dx*rho*cf*u*u)
            boundary=rec[0]["left"]-rec[-1]["right"]
            interior=math.fsum(rec[j]["left"]-rec[j-1]["right"] for j in range(1,CELLS))
            source=math.fsum(r["source"] for r in rec)
            change=math.fsum(r["energy_change"] for r in rec)
            diss=math.fsum(sampled)
            measure("window_energy_j",change-boundary-interior-source)
            nonzero|=max(abs(a["in_l"]),abs(a["in_r"]))>1e-14
            kinetic=[]
            for suffix,flow,momentum,sign in (("l",a["fa_l"],a["fq_l"],1.),("r",group[-1]["fa_r"],group[-1]["fq_r"],-1.)):
                area=a["area_"+suffix];p=a["p_"+suffix];v=a["in_"+suffix]
                ratio=area/ref
                phi=(beta/rho*area*((10/11)*ratio**10-3*ratio**(-1.5)) if venous
                     else beta*area**1.5/(3*rho*math.sqrt(ref)))
                measure("boundary_pressure_pa",p-pressure(area,ref,beta,offset,venous))
                measure("boundary_momentum_flux_m4_s2",momentum-flow*flow/area-phi)
                measure("boundary_volume_m3",v-sign*dt*flow)
                measure("junction_volume_m3",v+a["zero_"+suffix])
                measure("pressure_work_j",a["work_"+suffix]-p*v)
                kinetic.append(.5*rho*(flow/area)**2*v)
            pw=a["work_l"]+a["work_r"]
            kw=math.fsum(kinetic)
            # Exact accounting, not a sign claim for numerical dissipation:
            # physical face energy minus the discrete gradient contraction.
            defect=pw+kw-boundary-interior
            source_delta=source+diss
            measure("window_decomposition_j",change-(pw+kw-diss-defect+source_delta))
            values=(change,boundary,interior,source,diss,pw,kw,defect,source_delta)
            for name,v in zip(totals,values):
                totals[name].append(v)
            previous=group
        if not nonzero:
            raise ValueError("no driven native exchange")
        summary[mode]={key:math.fsum(v) for key,v in totals.items()}
    failed=[k for k,v in maxima.items() if v>LIMITS[k]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,
        "scope":"uniform elastic single-vessel native FV exact cell update and discrete-gradient energy contraction; no entropy stability or complete beat qualification",
        "limits":LIMITS,"maxima":maxima,"sha256":hashlib.sha256(data).hexdigest(),"windows":2*WINDOWS,
        "energy_terms":summary}


def fault_injection(data):
    rows=list(csv.reader(io.StringIO(data.decode("utf-8"))))
    variants=[]
    for key,value in (("fa_l",1.),("fq_r",1.),("pred_q",1.),("a1",-1.),("work_l",1.)):
        copy=[r[:] for r in rows]
        copy[1][HEADER.index(key)]=str(value)
        out=io.StringIO();csv.writer(out).writerows(copy);variants.append(out.getvalue().encode())
    variants.append(b"\n".join(data.splitlines()[:-1]))
    for bad in variants:
        try:
            report=audit(bad)
        except ValueError:
            continue
        if report["status"]!="fail":
            raise AssertionError("corrupt FV evidence passed")
    return len(variants)


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test();raise SystemExit(0)
    if len(sys.argv)!=3:
        raise SystemExit("usage: verify_native_fv_energy_ledger.py evidence.csv audit.json")
    data=pathlib.Path(sys.argv[1]).read_bytes()
    report=audit(data)
    if report["status"]=="pass":
        report["fault_injections_rejected"]=fault_injection(data)
    text=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
    pathlib.Path(sys.argv[2]).write_text(text+"\n",encoding="utf-8")
    print(text);raise SystemExit(0 if report["status"]=="pass" else 1)
