#!/usr/bin/env python3
"""Offline byte and phase-coverage review of the pinned Boileau author artifact.

No upstream mapper, solver, or previous numerical acceptance receipt is used.
Reference endpoints are interpolated only inside the original source support.
"""
import argparse
import ast
import bisect
import hashlib
import io
import json
import math
import pathlib
import re
import zipfile

RUN = 49273332580
ARTIFACT = 16745860186
HEAD = "9f197e18ace10ac8267f4372150fd36a5f387cc6"
EXPECTED_SHA = "25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b"
DOI = "10.6084/m9.figshare.1586944.v1"
CASES = {2: (1.1, ("FVM.txt",), 5), 3: (.955, ("FVM.txt",), 5),
         4: (1.1, ("FVM_AortaMid.txt", "FVM_IliacMid.txt"), 4)}


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def unique(pairs):
    result = {}
    for k, v in pairs:
        need(k not in result, "duplicate JSON key")
        result[k] = v
    return result


def load(raw):
    def reject(value):
        raise ValueError("nonfinite JSON: " + value)
    return json.loads(raw, object_pairs_hook=unique, parse_constant=reject)


def checked_zip(raw):
    z = zipfile.ZipFile(io.BytesIO(raw))
    entries = z.infolist()
    need(len(entries) == len(set(x.filename for x in entries)), "duplicate ZIP member")
    need(sum(x.file_size for x in entries) <= 512*1024**2, "oversized archive")
    for item in entries:
        path = pathlib.PurePosixPath(item.filename)
        need(not path.is_absolute() and ".." not in path.parts and "\\" not in item.filename
             and not (item.flag_bits & 1) and item.file_size <= 128*1024**2,
             "unsafe ZIP member")
    return z


def linear(t, x, y):
    need(x[0] <= t <= x[-1], "endpoint outside source support")
    i = bisect.bisect_left(x, t)
    if x[i] == t:
        return y[i]
    return y[i-1] + (y[i]-y[i-1])*(t-x[i-1])/(x[i]-x[i-1])


def integral(t, y):
    return math.fsum((b-a)*(u+v)/2 for a,b,u,v in zip(t,t[1:],y,y[1:]))


def series(raw, columns):
    rows = [tuple(map(float, s.split())) for s in raw.decode("ascii").splitlines() if s.strip()]
    need(len(rows) >= 2 and all(len(r) == columns and all(math.isfinite(x) for x in r) for r in rows),
         "invalid author table")
    t, p, q = ([r[k] for r in rows] for k in range(3))
    need(all(b > a for a,b in zip(t,t[1:])), "non-increasing author clock")
    return t, [v*1000 for v in p], [v*1e-6 for v in q]


def inflow(raw, period):
    text = raw.decode("ascii")
    declared = re.search(r"period T=([0-9.]+)", text)
    need(declared and float(declared[1]) == period, "inlet period mismatch")
    lines = [s.split("=",1)[1] for s in text.splitlines() if s.startswith("inflow=")]
    need(len(lines) == 1, "expected exactly one author Fourier formula")
    tree = ast.parse(lines[0], mode="eval")
    def evaluate(n, t):
        if isinstance(n, ast.Constant) and type(n.value) in (int,float):
            return float(n.value)
        if isinstance(n, ast.Name) and n.id in ("PI","T","t"):
            return {"PI":math.pi,"T":period,"t":t}[n.id]
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, (ast.UAdd,ast.USub)):
            return evaluate(n.operand,t)*(1 if isinstance(n.op,ast.UAdd) else -1)
        if isinstance(n, ast.BinOp):
            a,b=evaluate(n.left,t),evaluate(n.right,t)
            if isinstance(n.op,ast.Add): return a+b
            if isinstance(n.op,ast.Sub): return a-b
            if isinstance(n.op,ast.Mult): return a*b
            if isinstance(n.op,ast.Div): return a/b
        if isinstance(n, ast.Call) and isinstance(n.func,ast.Name) and n.func.id=="sin" and len(n.args)==1 and not n.keywords:
            return math.sin(evaluate(n.args[0],t))
        raise ValueError("unsupported author expression")
    ts=[period*k/10000 for k in range(10001)]
    qs=[evaluate(tree.body,t)*1e-6 for t in ts]
    need(all(math.isfinite(q) for q in qs) and abs(qs[0]-qs[-1])<=1e-12,"invalid periodic inlet")
    return {"member_sha256":sha(raw),"samples":len(qs),"min_m3_s":min(qs),"max_m3_s":max(qs),
            "volume_m3_per_beat":integral(ts,qs),"endpoint_difference_m3_s":qs[-1]-qs[0]}


def reference(raw,T,columns):
    t,p,q=series(raw,columns)
    k=math.floor((t[-1]+1e-10)/T)-1
    lo,hi=k*T,(k+1)*T
    need(k>=1 and t[0]<=lo<hi<=t[-1],"no full aligned author beat")
    grid=[lo]+[v for v in t if lo<v<hi]+[hi]
    P=[linear(v,t,p) for v in grid]; Q=[linear(v,t,q) for v in grid]
    need(min(P)>0 and max(map(abs,Q))>0,"invalid reference signal")
    return {"member_sha256":sha(raw),"source_rows":len(t),"source_time_s":[t[0],t[-1]],
            "selected_beat_s":[lo,hi],"phase_aligned_beat_index":k,"samples":len(grid),
            "pressure_range_pa":[min(P),max(P)],"flow_range_m3_s":[min(Q),max(Q)],
            "net_flow_m3_per_beat":integral(grid,Q),"pressure_endpoint_difference_pa":P[-1]-P[0],
            "flow_endpoint_difference_m3_s":Q[-1]-Q[0],"registered_pressure_rmse_limit_pa":.01*max(map(abs,P)),
            "registered_flow_rmse_limit_m3_s":.02*max(map(abs,Q))}


def review(path):
    raw=path.read_bytes();need(sha(raw)==EXPECTED_SHA,"outer artifact digest mismatch")
    with checked_zip(raw) as outer:
        metadata=load(outer.read("metadata.json")); receipt=load(outer.read("receipt.json")); prov=load(outer.read("derived.provenance.json"))
        need(metadata["id"]==receipt["article"]==1586944 and metadata["version"]==receipt["version"]==1
             and metadata["doi"]==receipt["doi"]==DOI and metadata["license"]["name"]==receipt["license"]["name"]=="CC0",
             "publisher metadata identity mismatch")
        need(sha(outer.read("metadata.json"))==receipt["metadata_sha256"] and
             sha(outer.read("receipt.json"))==prov["source_receipt_sha256"],"metadata receipt mismatch")
        pub={x["name"]:x for x in metadata["files"]}; rec={x["name"]:x for x in receipt["files"]}
        need(len(pub)==len(metadata["files"])==len(rec)==len(receipt["files"])==7 and set(pub)==set(rec),"publisher file inventory mismatch")
        derived=outer.read("derived.zip");need(sha(derived)==prov["derived_sha256"],"derived archive digest mismatch")
        result={}; members=set(); packages={}; provs={x["benchmark"]:x for x in prov["packages"]}
        with checked_zip(derived) as d:
            for name,entry in pub.items():
                b=outer.read(name); r=rec[name]; md5=hashlib.md5(b).hexdigest()
                need(entry["id"]==r["id"] and len(b)==entry["size"]==r["bytes"] and md5==entry["computed_md5"]==r["publisher_md5"]
                     and sha(b)==r["sha256"],"publisher file bytes mismatch: "+name)
                match=re.fullmatch(r"Benchmark([1-6])_.+\.zip",name)
                if not match: continue
                i=int(match[1]); root=name[:-4]+"/"; actual={}
                with checked_zip(b) as src:
                    for entry in src.infolist():
                        if entry.is_dir():continue
                        key=entry.filename;need(key.startswith(root) and key not in members,"unexpected nested package path")
                        data=src.read(key);need(data==d.read(key),"derived member bytes differ: "+key)
                        members.add(key);actual[key[len(root):]]=sha(data)
                txt={k:v for k,v in actual.items() if k.endswith(".txt") and k!="README.txt"}
                agg=sha("".join(f"{k}\t{txt[k]}\n" for k in sorted(txt)).encode())
                p=provs[i];need(p["package"]==name and p["package_sha256"]==sha(b) and p["txt_count"]==len(txt)
                             and p["txt_aggregate_sha256"]==agg and p["matches_uploaded_wiley"] is True,"text aggregate mismatch")
                packages[i]={"publisher_md5":md5,"sha256":sha(b),"exact_member_count":len(actual),"text_member_count":len(txt),"text_aggregate_sha256":agg}
                if i in CASES:
                    T,files,cols=CASES[i]; readme=d.read(root+"README.txt"); text=readme.decode("utf-8-sig")
                    span=[float(re.search(rf"{label}\s*=\s*([0-9.]+)\s*s",text)[1]) for label in ("tini","tend")]
                    need(abs(span[1]-span[0]-T)<1e-10,"README period mismatch")
                    refs={f:reference(d.read(root+"NumData/"+f),T,cols) for f in files}
                    result[i]={"period_s":T,"readme_reported_interval_s":span,"readme_sha256":sha(readme),
                               "inlet":inflow(d.read(root+"inflow.txt"),T),"references":refs,
                               "phase_selection_matches_readme":all(all(abs(a-b)<1e-10 for a,b in zip(x["selected_beat_s"],span)) for x in refs.values())}
            need(set(packages)==set(range(1,7)) and set(d.namelist())==members and set(result)==set(CASES),"incomplete derived member set")
    return {"schema":1,"status":"pass","scope":"author byte identity and phase-aligned reference coverage only; no native numerical acceptance",
            "source_run_id":RUN,"artifact_id":ARTIFACT,"source_head_sha":HEAD,"archive_sha256":EXPECTED_SHA,
            "doi":DOI,"license":"CC0","derived_sha256":sha(derived),"packages":packages,"cases":result,
            "wiley_equivalence_scope":"recomputed text aggregate agrees with prior Wiley mapping receipt, not a new comparison with the unavailable original Wiley ZIP"}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("archive",type=pathlib.Path);ap.add_argument("receipt",type=pathlib.Path)
    args=ap.parse_args();need(not args.receipt.exists() and not args.receipt.is_symlink(),"new receipt required")
    report=review(args.archive)
    with args.receipt.open("x",encoding="utf-8") as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write("\n")
    print(json.dumps(report,indent=2,sort_keys=True,allow_nan=False))
