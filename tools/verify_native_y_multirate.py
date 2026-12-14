#!/usr/bin/env python3
"""Independent reconstruction of accepted multirate Y/RCR evidence."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

from verify_native_y_rcr import PA_PER_MMHG, FIXED, E, R1, R2
from verify_native_y_multirate_raw import audit_raw, fault_injection

FIELDS = "mode,k,port,t0,t1,n0,n1,max_h0,max_dt1,p0,p1,s0,s1,storage_delta,external,q0d,q1d,work,ref_q1d,ref_work,v1_before,v1_after,max_area_error,max_flow_error".split(",")
LIMITS = {
    "storage_pressure_mmhg": 1e-6,
    "port_volume_m3": 2e-15,
    "reservoir_volume_m3": 2e-15,
    "compliance_volume_m3": 2e-12,
    "domain_volume_m3": 2e-15,
    "junction_volume_m3": 1e-15,
    "native_replay_volume_m3": 2e-15,
    "native_replay_work_j": 2e-12,
    "native_balance_m3": 2e-15,
    "global_balance_m3": 2e-13,
    "area_error_m2": 1e-12,
    "flow_error_m3_s": 1e-11,
}


def audit(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames != FIELDS:
        raise ValueError("invalid header")
    rows = list(reader)
    if len(rows) != 36:
        raise ValueError("expected 2 modes x 6 windows x 3 ports")
    maxima = dict.fromkeys(LIMITS, 0.)
    summary = {}
    def measure(key, value):
        if not math.isfinite(value):
            raise ValueError("nonfinite residual")
        maxima[key] = max(maxima[key], abs(value))
    for m, mode in enumerate(("held", "linear")):
        previous = None
        distinct = driven = False
        n0s, n1s = [], []
        for k in range(6):
            group = []
            for i in range(3):
                row = rows[18*m+3*k+i]
                if None in row or any(v is None for v in row.values()) or (row["mode"], row["k"], row["port"]) != (mode, str(k), str(i)):
                    raise ValueError("invalid row or index")
                x = {name: float(row[name]) for name in FIELDS[3:]}
                if not all(math.isfinite(v) for v in x.values()):
                    raise ValueError("nonfinite sample")
                if not (x["t1"] > x["t0"] >= 0 and x["max_h0"] > 0 and x["max_dt1"] > 0 and min(x["v1_before"], x["v1_after"]) > 0):
                    raise ValueError("invalid accepted time, CFL or inventory")
                h = x["t1"] - x["t0"]
                slack = 8*sys.float_info.epsilon*max(abs(x["t0"]), abs(x["t1"]), x["max_h0"])
                n0 = math.ceil((h-slack)/x["max_h0"])
                n1 = math.ceil(h/(.65*.8*x["max_dt1"]))
                if not (1 < n0 < 32 and 1 < n1 < 32 and x["n0"] == n0 and x["n1"] == n1):
                    raise ValueError("independent time-grid mismatch")
                if abs(h-1.20*x["max_dt1"]) > slack:
                    raise ValueError("unexpected macro-window")
                if previous is not None:
                    old = previous[i]
                    if (x["t0"], x["p0"], x["s0"], x["v1_before"]) != (old["t1"], old["p1"], old["s1"], old["v1_after"]):
                        raise ValueError("accepted history discontinuity")
                cap, f = 1./E[i], FIXED[i]/PA_PER_MMHG
                s = x["s0"]
                vp = ve = 0.
                for j in range(n0):
                    t0 = x["t0"] + h*j/n0
                    t1 = x["t1"] if j+1 == n0 else x["t0"] + h*(j+1)/n0
                    dt = t1-t0
                    a = 1. if mode == "held" else (j+1)/n0
                    p = ((1.-a)*x["p0"]+a*x["p1"])/PA_PER_MMHG
                    s = (cap*s+dt*(p/R1[i]+f/R2[i]))/(cap+dt*(1./R1[i]+1./R2[i]))
                    vp += dt*(p-s)/R1[i]*1e-6
                    ve += dt*(f-s)/R2[i]*1e-6
                measure("storage_pressure_mmhg", x["s1"]-s)
                measure("port_volume_m3", x["q0d"]-vp)
                measure("reservoir_volume_m3", x["external"]-ve)
                measure("compliance_volume_m3", x["storage_delta"]-cap*(x["s1"]-x["s0"])*1e-6)
                measure("domain_volume_m3", x["storage_delta"]-x["q0d"]-x["external"])
                measure("junction_volume_m3", x["q0d"]+x["q1d"])
                measure("native_replay_volume_m3", x["q1d"]-x["ref_q1d"])
                measure("native_replay_work_j", x["work"]-x["ref_work"])
                for key, field in (("area_error_m2", "max_area_error"), ("flow_error_m3_s", "max_flow_error")):
                    if x[field] < 0:
                        raise ValueError("negative reported absolute error")
                    measure(key, x[field])
                driven |= abs(x["q1d"]) > 1e-13
                distinct |= n0 != n1
                group.append(x)
            a = group[0]
            shared = ("t0", "t1", "n0", "n1", "max_h0", "max_dt1", "v1_before", "v1_after", "max_area_error", "max_flow_error")
            if any(g[key] != a[key] for g in group for key in shared):
                raise ValueError("inconsistent window-level receipt")
            dv = a["v1_after"]-a["v1_before"]
            measure("native_balance_m3", dv-math.fsum(g["q1d"] for g in group))
            measure("global_balance_m3", dv+math.fsum(g["storage_delta"]-g["external"] for g in group))
            n0s.append(int(a["n0"]))
            n1s.append(int(a["n1"]))
            previous = group
        if not (distinct and driven):
            raise ValueError("missing multirate or nonzero exchange")
        summary[mode] = {"zero_substeps": n0s, "native_substeps": n1s}
    failed = [k for k,v in maxima.items() if v > LIMITS[k]]
    return {"schema": 1, "scope": "synthetic native Y/RCR fixed-grid full-field multirate",
            "sha256": hashlib.sha256(data).hexdigest(), "status": "fail" if failed else "pass",
            "failed": failed, "limits": LIMITS, "maxima": maxima, "cases": summary}


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: verify_native_y_multirate.py evidence.csv audit.json")
    summary = pathlib.Path(sys.argv[1]).read_bytes()
    result = audit(summary)
    ports = pathlib.Path(sys.argv[1]+".ports.csv").read_bytes()
    cells = pathlib.Path(sys.argv[1]+".cells.csv").read_bytes()
    raw = audit_raw(summary, ports, cells)
    if result["status"] == "pass" and raw["status"] == "pass":
        raw["fault_injections_rejected"] = fault_injection(summary, ports, cells)
    else:
        result["status"] = "fail"
    result["raw_fv"] = raw
    report = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
    pathlib.Path(sys.argv[2]).write_text(report+"\n", encoding="utf-8")
    print(report)
    raise SystemExit(0 if result["status"] == "pass" else 1)
