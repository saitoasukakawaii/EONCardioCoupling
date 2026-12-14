#!/usr/bin/env python3
"""Independent raw receipt audit of the controlled native three-domain full-field ring."""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path

PORTS = ("zero_A", "zero_V", "one_A", "one_B", "fsi_1", "fsi_7")
PRESSURES = ("p_A", "p_interface", "p_V")
DOMAINS = ("zero", "one", "fsi")
WINDOWS = (.0005, .0004, .00035)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def audit(path):
    with path.open(newline="", encoding="utf-8") as f:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
    require(len(rows) == len(WINDOWS) and all(math.isfinite(v) for r in rows for v in r.values()),
            "incomplete/nonfinite full-field ring evidence")
    previous = None
    activity = {"one": 0., "fsi": 0.}
    maxima = dict(junction_m3=0., domain_m3=0., pressure_pa=0., exchange_m3=0.,
                  work_j=0., global_inventory_m3=0.)
    budget = 0.
    initial = {d: rows[0][d+"_before"] for d in DOMAINS}
    last = 0.
    for step, (r, h) in enumerate(zip(rows, WINDOWS), 1):
        require(r["step"] == step and r["t0"] == last and r["t1"] == last+h,
                "accepted ring clock mismatch")
        dt = r["t1"]-r["t0"]
        last = r["t1"]
        require(r["newton_iterations"] >= 1 and r["linear_iterations"] >= 1 and r["matvecs"] > 0
                and r["evaluations"] >= r["newton_iterations"]+1
                and 0 <= r["internal_residual"] <= 1e-9,
                "simultaneous Newton execution not evidenced")
        require(r["one_substeps"] == r["reference_one_substeps"] == r["generations"] == 1,
                "different time grids or candidate generation count")
        for key, limit in (("zero_field_error", 2e-5), ("one_field_error", 2e-6), ("fsi_field_error", 2e-6)):
            require(0 <= r[key] <= limit, "endpoint field parity failure: "+key)
        require(r["fsi_field_update"] > 1e-10, "trivial FSI state")
        for key in PRESSURES+PORTS:
            error = abs(r[key]-r["reference_"+key])
            metric, limit = ("pressure_pa", 1e-6) if key in PRESSURES else ("exchange_m3", 1e-11)
            require(error < limit, "condensed parity failure: "+key)
            maxima[metric] = max(maxima[metric], error)
        for a, b in (("zero_A","one_A"),("one_B","fsi_1"),("fsi_7","zero_V")):
            defect = abs(math.fsum((r[a],r[b])))
            require(defect <= dt*1e-10+1e-8*(abs(r[a])+abs(r[b])), "junction imbalance")
            maxima["junction_m3"] = max(maxima["junction_m3"], defect)
            budget += defect
        for d, keys in zip(DOMAINS, (PORTS[:2],PORTS[2:4],PORTS[4:])):
            before, after = r[d+"_before"], r[d+"_after"]
            require(previous is None or before == previous[d+"_after"], "restart inventory discontinuity")
            if d != "zero":
                require(before > 0 and after > 0, "nonpositive spatial inventory")
                activity[d] += math.fsum(abs(r[k]) for k in keys)
            inward = math.fsum(r[k] for k in keys)
            defect = abs(math.fsum((after,-before,-inward)))
            limit = 5e-7+.03*abs(inward) if d == "fsi" else 1e-12
            require(defect < limit, "domain inventory failure: "+d)
            maxima["domain_m3"] = max(maxima["domain_m3"], defect)
            budget += limit
        drift = abs(math.fsum(r[d+"_after"]-initial[d] for d in DOMAINS))
        require(drift <= budget, "global cumulative inventory budget")
        maxima["global_inventory_m3"] = max(maxima["global_inventory_m3"], drift)
        for work, p, port, sign in (("fsi_work_1","p_interface","fsi_1",-1),
                                    ("fsi_work_7","p_V","fsi_7",-1),
                                    ("one_work_A","p_A","one_A",1),
                                    ("one_work_B","p_interface","one_B",1)):
            defect = abs(r[work]-sign*r[p]*r[port])
            require(defect < 1e-12, "signed pressure-work failure: "+work)
            maxima["work_j"] = max(maxima["work_j"], defect)
        previous = r
    require(min(activity.values()) > 1e-10, "trivial spatial-domain transport")
    return {"status":"pass","scope":"three controlled single-rank native 0D-1D-3D full-field BE windows",
            "sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"windows":len(rows),
            "maxima":maxima,"activity_m3":activity,"cumulative_inventory_budget_m3":budget}


if __name__ == "__main__":
    source, target = map(Path, sys.argv[1:])
    require(source.resolve() != target.resolve(), "cannot overwrite raw evidence")
    report = audit(source)
    target.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(report,allow_nan=False))
