#!/usr/bin/env python3
"""Independent raw-data audit of native coupled time/space refinement."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

LEVELS = {"t0": (16,128), "t1": (16,256), "t2": (16,512), "t3": (16,1024),
          "s0": (8,1024), "s2": (32,1024), "s3": (64,1024)}
SERIES = {"time": ("t0","t1","t2","t3"), "space": ("s0","t3","s2","s3")}
T, PHASES, BINS = 1./64., 16, 8
LENGTH, AREA_SCALE, FLOW_SCALE, PRESSURE_SCALE = .1, math.pi*.003**2, 1e-5, 400.
PA_PER_MMHG = 133.322387415
FIXED, E, R1, R2 = (10400.,9600.), (5.,4.), (.4,.5), (.6,.7)
LIMITS = {
    "rcr_pressure_mmhg": 1e-6, "rcr_port_m3": 2e-15,
    "rcr_reservoir_m3": 2e-15, "rcr_compliance_m3": 2e-12,
    "rcr_balance_m3": 2e-15, "junction_m3": 1e-15,
    "native_balance_m3": 2e-15, "global_balance_m3": 2e-13,
    "pressure_work_j": 2e-12, "field_inventory_m3": 2e-12,
}
MIN_RATIO = 1.05
MIN_FIELD_SIGNAL = 1e-9
LEDGER_FIELDS = "case,k,t0,t1,cells,max_dt1,v1_before,v1_after".split(",") + [
    f"{name}_{i}" for i in range(2)
    for name in ("p0","p1","s0","s1","v0","v1","external","q0d","q1d","work")]
FIELD_FIELDS = "case,phase,time_s,cell,area_m2,flow_m3_s".split(",")


def rows(data, header):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames != header:
        raise ValueError("unexpected evidence header")
    for row in reader:
        if None in row or any(v is None for v in row.values()):
            raise ValueError("malformed evidence row")
        yield row


def numbers(row, names):
    values = {key: float(row[key]) for key in names}
    if not all(math.isfinite(x) for x in values.values()):
        raise ValueError("nonfinite evidence")
    return values


def project(values):
    """Conservative averaging onto eight common spatial control volumes."""
    if len(values) % BINS or len(values) < BINS:
        raise ValueError("incompatible nested mesh")
    n = len(values)//BINS
    return [math.fsum(values[i*n:(i+1)*n])/n for i in range(BINS)]


def rms(values):
    return math.sqrt(math.fsum(v*v for v in values)/len(values))


def errors(a, b):
    da = rms([(x-y)/AREA_SCALE for x,y in zip(a["area"],b["area"])])
    dq = rms([(x-y)/FLOW_SCALE for x,y in zip(a["flow"],b["flow"])])
    dp = rms([(x-y)/PRESSURE_SCALE for x,y in zip(a["pressure"],b["pressure"])])
    return {"field": math.hypot(da,dq), "area": da, "flow": dq, "pressure": dp}


def refinement(ids, samples):
    reference = samples[ids[-1]]
    to_fine = [errors(samples[i],reference) for i in ids[:-1]]
    adjacent = [errors(samples[a],samples[b]) for a,b in zip(ids[:-1],ids[1:])]
    e = [x["field"] for x in to_fine]
    # Reference is finite, so these are empirical self-convergence estimates,
    # not formal convergence orders or errors against an exact PDE solution.
    orders = []
    for a,b in zip(adjacent[:-1],adjacent[1:]):
        orders.append(math.log2(a["field"]/b["field"])
                      if a["field"] > 0. and b["field"] > 0. else None)
    ratios = [a/b if b > 0. else None for a,b in zip(e[:-1],e[1:])]
    passed = all(r is not None and r >= MIN_RATIO for r in ratios) and e[-1] > 0.
    return {"levels": list(ids), "to_finest": to_fine, "adjacent": adjacent,
            "field_error_ratios": ratios, "adjacent_observed_orders": orders, "pass": passed}


def audit(ledger_bytes, field_bytes):
    maxima = dict.fromkeys(LIMITS,0.)
    def measure(key,value):
        if not math.isfinite(value):
            raise ValueError("nonfinite reconstructed residual")
        maxima[key] = max(maxima[key],abs(value))
    ledger = iter(rows(ledger_bytes,LEDGER_FIELDS))
    receipts = {}
    for ident,(cells,steps) in LEVELS.items():
        previous = None
        volumes, pressures = [], []
        external_total = 0.
        min_cfl_margin = math.inf
        for k in range(steps):
            row = next(ledger,None)
            if row is None or (row["case"],row["k"]) != (ident,str(k)):
                raise ValueError("missing or unordered macro-window")
            x = numbers(row,LEDGER_FIELDS[2:])
            t0,t1 = T*k/steps,T*(k+1)/steps
            h = t1-t0
            if x["t0"] != t0 or x["t1"] != t1 or x["cells"] != cells:
                raise ValueError("refinement time/space grid mismatch")
            if x["max_dt1"] <= 0 or h >= .65*x["max_dt1"] or min(x["v1_before"],x["v1_after"]) <= 0:
                raise ValueError("CFL or inventory invalid")
            min_cfl_margin = min(min_cfl_margin,x["max_dt1"]/h)
            if previous is None:
                initial_inventory = x["v1_before"]
                volumes.append(initial_inventory)
                pressures.extend([10000.,10000.])
            elif x["v1_before"] != previous["v1_after"]:
                raise ValueError("native volume discontinuity")
            for i in range(2):
                p0,p1,s0,s1,v0,v1,ext,q0,q1,w = (
                    x[f"{name}_{i}"] for name in
                    ("p0","p1","s0","s1","v0","v1","external","q0d","q1d","work"))
                if previous is None:
                    if p0 != 10000. or abs(s0-10000./PA_PER_MMHG)>1e-6 or abs(v0)>1e-15:
                        raise ValueError("wrong initial RCR state")
                elif (p0,s0,v0) != (previous[f"p1_{i}"],previous[f"s1_{i}"],previous[f"v1_{i}"]):
                    raise ValueError("RCR history discontinuity")
                cap,f,p = 1./E[i],FIXED[i]/PA_PER_MMHG,p1/PA_PER_MMHG
                s = (cap*s0+h*(p/R1[i]+f/R2[i]))/(cap+h*(1./R1[i]+1./R2[i]))
                measure("rcr_pressure_mmhg",s1-s)
                measure("rcr_port_m3",q0-h*(p-s)/R1[i]*1e-6)
                measure("rcr_reservoir_m3",ext-h*(f-s)/R2[i]*1e-6)
                measure("rcr_compliance_m3",v1-v0-cap*(s1-s0)*1e-6)
                measure("rcr_balance_m3",v1-v0-q0-ext)
                measure("junction_m3",q0+q1)
                measure("pressure_work_j",w-p1*q1)
                external_total += ext
            dv = x["v1_after"]-x["v1_before"]
            measure("native_balance_m3",dv-math.fsum(x[f"q1d_{i}"] for i in range(2)))
            measure("global_balance_m3",x["v1_after"]-initial_inventory+
                    math.fsum(x[f"v1_{i}"] for i in range(2))-external_total)
            if (k+1)%(steps//PHASES)==0:
                volumes.append(x["v1_after"])
                pressures.extend([x["p1_0"],x["p1_1"]])
            previous = x
        receipts[ident] = {"volumes": volumes, "pressure": pressures, "min_cfl_margin": min_cfl_margin}
    if next(ledger,None) is not None:
        raise ValueError("unexpected additional macro-windows")
    fields = iter(rows(field_bytes,FIELD_FIELDS))
    samples, signals = {}, {}
    for ident,(cells,steps) in LEVELS.items():
        areas,flows = [],[]
        for phase in range(PHASES+1):
            a,q = [],[]
            for cell in range(cells):
                row = next(fields,None)
                if row is None or (row["case"],row["phase"],row["cell"]) != (ident,str(phase),str(cell)):
                    raise ValueError("missing or unordered cell sample")
                x = numbers(row,("time_s","area_m2","flow_m3_s"))
                if x["time_s"] != T*phase/PHASES or x["area_m2"] <= 0:
                    raise ValueError("invalid sample time or area")
                a.append(x["area_m2"]);q.append(x["flow_m3_s"])
            measure("field_inventory_m3",LENGTH/cells*math.fsum(a)-receipts[ident]["volumes"][phase])
            areas.extend(project(a));flows.extend(project(q))
        signals[ident] = max(abs(q)/FLOW_SCALE for q in flows)
        if signals[ident] <= MIN_FIELD_SIGNAL:
            raise ValueError("trivial zero-flow refinement experiment")
        samples[ident] = {"area":areas,"flow":flows,"pressure":receipts[ident]["pressure"]}
    if next(fields,None) is not None:
        raise ValueError("unexpected additional cell samples")
    series = {key:refinement(ids,samples) for key,ids in SERIES.items()}
    failed = [key for key,v in maxima.items() if v>LIMITS[key]]
    failed.extend(key+"_refinement" for key,v in series.items() if not v["pass"])
    return {"schema":1, "scope":"synthetic native held 0D–1D refinement, finite reference",
            "status":"fail" if failed else "pass","failed":failed,
            "ledger_sha256":hashlib.sha256(ledger_bytes).hexdigest(),
            "fields_sha256":hashlib.sha256(field_bytes).hexdigest(),
            "levels":{k:{"cells":n,"macro_steps":s,"dt_s":T/s,"dx_m":LENGTH/n,
                         "max_dimensionless_flow":signals[k],"min_cfl_margin":receipts[k]["min_cfl_margin"]}
                      for k,(n,s) in LEVELS.items()},
            "limits":LIMITS,"maxima":maxima,"minimum_field_error_ratio":MIN_RATIO,"series":series}


def self_test():
    if project(list(range(16))) != [i+.5 for i in range(0,16,2)]:
        raise AssertionError("conservative projection")
    ids=("a","b","c","d")
    samples={i:{"area":[AREA_SCALE],"flow":[FLOW_SCALE*e],"pressure":[0.]}
             for i,e in zip(ids,(8.,4.,2.,1.))}
    a=refinement(ids,samples)
    if not a["pass"] or any(abs(p-1.)>1e-12 for p in a["adjacent_observed_orders"]):
        raise AssertionError("known first-order refinement")
    samples["b"]["flow"]=[100.*FLOW_SCALE]
    if refinement(ids,samples)["pass"]:
        raise AssertionError("nonconvergent refinement accepted")
    print("refinement projection, order and rejection arithmetic passed")


if __name__ == "__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
    else:
        if len(sys.argv)!=4:
            raise SystemExit("usage: verify_native_refinement.py ledger.csv fields.csv audit.json")
        report=audit(pathlib.Path(sys.argv[1]).read_bytes(),pathlib.Path(sys.argv[2]).read_bytes())
        text=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
        pathlib.Path(sys.argv[3]).write_text(text+"\n",encoding="utf-8")
        print(text)
        raise SystemExit(0 if report["status"]=="pass" else 1)
