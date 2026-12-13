#!/usr/bin/env python3
"""Phase-aligned, SI-aware comparison of a single published and simulated beat.

No fitted time shift, pressure offset, amplitude scaling, or extrapolation.
Both input files and provenance are bound by SHA-256 in the case manifest.
"""
import bisect
import csv
import hashlib
import json
import math
import pathlib
import sys

UNITS = {
    "pressure": {"Pa": 1., "mmHg": 133.322387415, "kPa": 1000., "dyn/cm2": .1},
    "flow": {"m3/s": 1., "mL/s": 1e-6, "L/min": 1e-3/60, "cm3/s": 1e-6},
    "area": {"m2": 1., "cm2": 1e-4, "mm2": 1e-6},
}
TIME = {"s": 1., "ms": .001}

def positive(x):
    return math.isfinite(x) and x>0

def read_file(root, spec):
    p=(root/spec["file"]).resolve()
    data=p.read_bytes()
    digest=hashlib.sha256(data).hexdigest()
    if digest!=spec["sha256"]:
        raise ValueError(f"input digest mismatch: {p}")
    if not spec.get("source"):
        raise ValueError("missing waveform provenance")
    with p.open(newline="",encoding="utf-8-sig") as stream:
        reader=csv.DictReader(stream)
        fields=reader.fieldnames
        if not fields or len(set(fields))!=len(fields):
            raise ValueError("invalid CSV columns")
        rows=list(reader)
    if len(rows)<2 or any(None in row or any(v is None for v in row.values()) for row in rows):
        raise ValueError("invalid CSV row shape or insufficient data")
    offset=float(spec["phase_origin_s"])
    if not math.isfinite(offset):
        raise ValueError("nonfinite phase origin")
    t=[float(row[spec["time_column"]])*TIME[spec["time_unit"]]-offset for row in rows]
    if not all(math.isfinite(v) for v in t) or any(b<=a for a,b in zip(t,t[1:])):
        raise ValueError("nonfinite or non-increasing time grid")
    return rows,t,digest

def trace(rows,spec,kind):
    factor=UNITS[kind][spec["unit"]]
    sign=spec.get("sign",1)
    if sign not in (-1,1) or (kind!="flow" and sign!=1):
        raise ValueError("invalid orientation")
    values=[float(row[spec["column"]])*factor*sign for row in rows]
    if not all(math.isfinite(x) for x in values):
        raise ValueError("nonfinite waveform")
    return values

def interpolate(t,v,x):
    j=bisect.bisect_left(t,x)
    if j<len(t) and t[j]==x:
        return v[j]
    if j==0 or j==len(t):
        raise ValueError("waveform would require extrapolation")
    a=(x-t[j-1])/(t[j]-t[j-1])
    return (1-a)*v[j-1]+a*v[j]

def compare(t0,v0,t1,v1,period):
    # Integrate errors exactly for the union of the piecewise-linear knots.
    # Tiny differences in decimal conversion are snapped only at endpoints.
    for t in (t0,t1):
        slack=8*math.ulp(max(1.,period))
        if abs(t[0])<=slack:
            t[0]=0.
        if abs(t[-1]-period)<=slack:
            t[-1]=period
        if t[0]>0 or t[-1]<period or any(b<=a for a,b in zip(t,t[1:])):
            raise ValueError("waveform must cover the declared full phase interval")
    grid=sorted({0.,period,*[x for x in t0 if 0<x<period],*[x for x in t1 if 0<x<period]})
    a=[interpolate(t0,v0,t) for t in grid]
    b=[interpolate(t1,v1,t) for t in grid]
    e=[y-x for x,y in zip(a,b)]
    sq=mean=abserr=ia=ib=0.
    for j in range(len(grid)-1):
        h=grid[j+1]-grid[j]
        x,y=e[j:j+2]
        sq+=h*(x*x+x*y+y*y)/3
        mean+=h*(x+y)/2
        if x*y>=0:
            abserr+=h*(abs(x)+abs(y))/2
        else:
            abserr+=h*(x*x+y*y)/(2*(abs(x)+abs(y)))
        ia+=h*(a[j]+a[j+1])/2
        ib+=h*(b[j]+b[j+1])/2
    rmse=math.sqrt(max(0.,sq/period))
    span=max(a)-min(a)
    out={"rmse_si":rmse,"mae_si":abserr/period,"bias_si":mean/period,
         "linf_si":max(abs(x) for x in e),"reference_min_si":min(a),
         "reference_max_si":max(a),"simulation_min_si":min(b),"simulation_max_si":max(b),
         "reference_integral_si_s":ia,"simulation_integral_si_s":ib,
         "integral_error_si_s":ib-ia,"reference_peak_phase_s":grid[a.index(max(a))],
         "simulation_peak_phase_s":grid[b.index(max(b))],
         "nrmse_peak_to_peak":rmse/span if span>0 else None}
    if not all(x is None or math.isfinite(x) for x in out.values()):
        raise ValueError("nonfinite metric")
    return out

def run(manifest):
    spec=json.loads(manifest.read_text(encoding="utf-8"))
    if spec.get("schema")!=1 or not spec.get("case_id") or not spec.get("reference_doi"):
        raise ValueError("missing case identity or source DOI")
    period=float(spec["period_s"])
    if not positive(period):
        raise ValueError("invalid period")
    r,t0,sha0=read_file(manifest.parent,spec["reference"])
    s,t1,sha1=read_file(manifest.parent,spec["simulation"])
    results={}
    for ch in spec["channels"]:
        name,kind=ch["name"],ch["kind"]
        if not name or name in results or kind not in UNITS:
            raise ValueError("invalid or duplicate channel")
        result=compare(t0.copy(),trace(r,ch["reference"],kind),
                       t1.copy(),trace(s,ch["simulation"],kind),period)
        limits=ch["limits"]
        if not limits:
            raise ValueError("no predeclared metric acceptance limits")
        checks={}
        for key,limit in limits.items():
            if key not in ("rmse_si","mae_si","bias_si","linf_si","nrmse_peak_to_peak","integral_error_si_s"):
                raise ValueError("unsupported acceptance metric")
            limit=float(limit)
            if not positive(limit):
                raise ValueError("invalid acceptance limit")
            value=result[key]
            checks[key]={"limit":limit,"pass":value is not None and abs(value)<=limit}
        results[name]={"kind":kind,"metrics":result,"checks":checks,
                       "pass":all(x["pass"] for x in checks.values())}
    if not results:
        raise ValueError("no comparison channels")
    return {"schema":1,"case_id":spec["case_id"],"reference_doi":spec["reference_doi"],
            "reference_sha256":sha0,"simulation_sha256":sha1,
            "manifest_sha256":hashlib.sha256(manifest.read_bytes()).hexdigest(),
            "period_s":period,"status":"pass" if all(x["pass"] for x in results.values()) else "fail",
            "channels":results}

if __name__=="__main__":
    if len(sys.argv)!=3:
        raise SystemExit("usage: compare_waveforms.py case.json metrics.json")
    report=run(pathlib.Path(sys.argv[1]))
    text=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
    pathlib.Path(sys.argv[2]).write_text(text+"\n",encoding="utf-8")
    print(text)
    raise SystemExit(0 if report["status"]=="pass" else 1)
