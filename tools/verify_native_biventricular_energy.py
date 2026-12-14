#!/usr/bin/env python3
"""Replay VAL-08e3 on the existing VAL-08e1/e2 artifact, without any solver."""
import hashlib
import json
import math
import pathlib
import sys

from beat_energy import domain_energy, fv_storage, self_test
from verify_native_biventricular_beat import audit, read, snapshot, PREFIXES
from verify_native_biventricular_full_field import HEART, BED, BED_EP, heart_elastance

LIMITS = {"step_0d_balance_j":2e-9, "cumulative_0d_balance_j":2e-7,
          "storage_identity_j":5e-10, "branch_work_j":5e-10,
          "interface_work_j":5e-11, "cumulative_interface_work_j":2e-8}
TERMS = ("storage_delta_j","active_input_j","be_dissipation_j",
         "resistive_dissipation_j","port_work_j","storage_pv_j","energy_residual_j")


def energy_audit(data, receipt):
    digest=hashlib.sha256(data).hexdigest()
    if not isinstance(receipt,dict) or receipt.get("status")!="pass" or receipt.get("sha256")!=digest:
        raise ValueError("require original passing beat receipt bound to raw CSV digest")
    baseline=audit(data)
    if baseline["status"]!="pass":
        raise ValueError("original beat gates failed on independent replay")
    maxima=dict.fromkeys(LIMITS,0.)
    previous={}
    sums={prefix:{name:{term:[] for term in TERMS} for name in ("heart","bed")} for prefix in PREFIXES}
    work={prefix:[] for prefix in PREFIXES}
    interface={prefix:[] for prefix in PREFIXES}
    fv_initial={}
    fv_final={}
    count=0

    def measure(key,value):
        if not math.isfinite(value):
            raise ValueError("nonfinite reconstructed energy")
        maxima[key]=max(maxima[key],abs(value))

    for k,row in enumerate(read(data)):
        t0,t1=row["t0"],row["t1"]
        for prefix in PREFIXES:
            x=snapshot(row,prefix)
            fv_final[prefix]=fv_storage(x["a"],x["f"])
            if not k:
                fv_initial[prefix]=fv_final[prefix]
            else:
                old=previous[prefix]
                h=domain_energy(t1-t0,heart_elastance(t0),heart_elastance(t1),
                    old["hv"],x["hv"],x["hp"],x["hq"],HEART,
                    [x["p"][0],x["p"][3]],x["q"][:2])
                b=domain_energy(t1-t0,BED_EP,BED_EP,old["bv"],x["bv"],
                    x["bp"],x["bq"],BED,[x["p"][1],x["p"][2]],x["q"][6:])
                for name,result in (("heart",h),("bed",b)):
                    measure("step_0d_balance_j",result["energy_residual_j"])
                    measure("storage_identity_j",result["max_storage_identity_error_j"])
                    measure("branch_work_j",result["max_branch_work_error_j"])
                    for term in TERMS:
                        sums[prefix][name][term].append(result[term])
                # All four matched interfaces, not only net cancellation.
                inward_0d=(x["q"][0],x["q"][6],x["q"][7],x["q"][1])
                residuals=[p*v+w for p,v,w in zip(x["p"],inward_0d,x["work"])]
                for error in residuals:
                    measure("interface_work_j",error)
                interface[prefix].extend(residuals)
                work[prefix].append(math.fsum(x["work"]))
            previous[prefix]=x
        count=k

    if count!=baseline["windows"]:
        raise ValueError("energy audit window count differs from baseline")
    result={}
    for prefix in PREFIXES:
        domains={name:{term:math.fsum(values) for term,values in entries.items()}
                 for name,entries in sums[prefix].items()}
        for r in domains.values():
            measure("cumulative_0d_balance_j",r["energy_residual_j"])
        measure("cumulative_interface_work_j",math.fsum(interface[prefix]))
        dk=fv_final[prefix][0]-fv_initial[prefix][0]
        du=fv_final[prefix][1]-fv_initial[prefix][1]
        port=math.fsum(work[prefix])
        result[prefix[:-1]]={"domains":domains,"interface_work_mismatch_j":math.fsum(interface[prefix]),
            "fv_storage_diagnostic":{"kinetic_delta_j":dk,"static_wall_potential_delta_j":du,
                "inward_pressure_work_j":port,"unresolved_pressure_work_minus_storage_j":port-dk-du,
                "closure_status":"not_qualified_missing_face_energy_flux_and_source_terms"}}
    failed=[key for key,value in maxima.items() if value>LIMITS[key]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,
        "scope":"ideal-valve 0D BE energy identities and matched pressure-work interface; FV storage diagnostic only",
        "native_1d_energy_closure":"not_qualified","sha256":digest,"windows":count,
        "limits":LIMITS,"maxima":maxima,"trajectories":result}


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
        raise SystemExit(0)
    if len(sys.argv)!=4:
        raise SystemExit("usage: verify_native_biventricular_energy.py beat.csv beat_audit.json energy_audit.json")
    data=pathlib.Path(sys.argv[1]).read_bytes()
    receipt=json.loads(pathlib.Path(sys.argv[2]).read_text(encoding="utf-8"))
    report=energy_audit(data,receipt)
    text=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
    pathlib.Path(sys.argv[3]).write_text(text+"\n",encoding="utf-8")
    print(text)
    raise SystemExit(0 if report["status"]=="pass" else 1)
