#!/usr/bin/env python3
"""Independent strict single-substep native periodic discretization audit.

Only uniform cell-centred vessel meshes and one native update per macro window
are qualified. Multi-rate calculations are retained but not accepted by this gate.
"""
import csv
import io
import json
import math
import pathlib
import sys
import tempfile

from verify_literature_refinement import positive, nonempty, sha256, unique_object, reject_constant, write_report
from export_periodic_waveforms import table, finite, integer, index, keyed

NAMES = ("complete.json", "periodic.json", "periodic_channels.csv",
         "periodic_labels.csv", "periodic_windows.csv")
WINDOW_HEADER = "beat,phase,nominal_window,t0_s,t1_s,rejected_steps,domain,dimension,native_substeps".split(",")


def parse(raw):
    return json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_constant)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def same(a, b):
    return abs(a-b) <= 16*max(math.ulp(a), math.ulp(b))


def mesh_evidence(config, channels, labels):
    expected = {}
    domains = {}
    for i, d in enumerate(config["domains"]):
        kind = d["dimension"]
        require(kind in ("0d","1d","storage"), "unsupported domain dimension")
        if kind in ("0d","1d"):
            domains[i] = kind
        if kind == "1d":
            for v in d["config"]["network"]:
                key = (i, nonempty(v["label"]))
                require(key not in expected, "duplicate expected vessel label")
                expected[key] = (integer(v["M"],2), positive(v["L"]))
    require(set(domains.values()) == {"0d","1d"} and bool(expected), "native mixed network required")
    require(set(channels) == set(labels), "channel/label set mismatch")
    actual = {}
    for k, label in labels.items():
        if label["cell"] == "" and label["x_m"] == "":
            continue
        require(label["cell"] != "" and label["x_m"] != "", "incomplete cell coordinate")
        key = (index(label["domain"]), label["object"])
        require(key in expected, "unexpected native vessel")
        j, x = index(label["cell"]), finite(label["x_m"])
        kind = channels[k]["kind"]
        require(kind in ("area_m2","flow_m3_s","pressure_pa"), "unexpected cell channel kind")
        # Previous-area history is explicitly named by the native observer.
        if k == f"d{key[0]}_{key[1]}_prev_a_{j}":
            require(kind == "area_m2", "invalid previous-area kind")
            kind = "previous_area"
        record = actual.setdefault(key,{}).setdefault(j,{})
        require(kind not in record, "duplicate native cell quantity")
        record[kind] = x
    require(set(actual) == set(expected), "missing native vessel")
    mesh = []
    for key,(n,length) in sorted(expected.items()):
        cells = actual[key]
        require(set(cells) == set(range(n)), "actual cell count or indices differ from effective configuration")
        coordinates = []
        dx = length/n
        for j in range(n):
            row = cells[j]
            require({"area_m2","flow_m3_s","pressure_pa"}.issubset(row),
                    "missing elastic instantaneous cell fields; viscoelastic pressure not qualified")
            x = row["area_m2"]
            require(all(same(v,x) for v in row.values()), "inconsistent native cell coordinates")
            require(math.isclose(x,(j+.5)*dx,rel_tol=1e-12,abs_tol=1e-12*dx),
                    "native coordinates do not match uniform cell-centred mesh")
            coordinates.append(x)
        mesh.append({"domain":key[0],"vessel":key[1],"length_m":length,
                     "cells":n,"dx_m":dx,"actual_centres_m":coordinates})
    return mesh, domains


def audit_trace(config_bytes, inputs):
    """Account for actual windows, including retries/subcycling; not a strict pass."""
    config = parse(config_bytes)
    s = config["settings"]
    meta, done = parse(inputs["periodic.json"]), parse(inputs["complete.json"])
    require(done.get("status") == "completed" and done.get("mode") == "periodic"
            and type(meta["converged"]) is bool and done.get("converged") is meta["converged"],
            "inconsistent native completion")
    period = 60./positive(s["hr"])
    phases = integer(s["periodic"]["phases"],2)
    cycles = integer(meta["cycles"],1)
    require(cycles <= integer(s["periodic"]["max_cycles"],1)
            and integer(meta["phases"],2) == phases and same(positive(meta["period_s"]),period),
            "native trace horizon differs from configuration")
    domains = {i:d["dimension"] for i,d in enumerate(config["domains"]) if d["dimension"] in ("0d","1d")}
    require(set(domains.values()) == {"0d","1d"}, "native mixed network required")
    nominal = math.ceil((period/phases)/positive(s["macro_dt_s"]))
    require(1 <= nominal <= 10000 and phases*cycles*nominal <= 200000, "nominal window budget exceeded")
    reader = csv.DictReader(io.StringIO(inputs["periodic_windows.csv"].decode("utf-8"),newline=""),strict=True)
    require(reader.fieldnames == WINDOW_HEADER,"unexpected accepted-window evidence header")
    accepted,rejected = 0,0
    totals = dict.fromkeys(domains,0)
    maxima = dict.fromkeys(domains,0)
    previous = 0.
    for b in range(1,cycles+1):
        for p in range(1,phases+1):
            start = period*((b-1)+(p-1)/phases)
            stop = period*((b-1)+p/phases)
            for w in range(1,nominal+1):
                target = stop if w == nominal else start+(stop-start)*(w/nominal)
                require(target > previous, "nonpositive nominal window")
                while previous < target:
                    endpoints = None
                    for domain,kind in domains.items():
                        row = next(reader,None)
                        require(row is not None and None not in row and None not in row.values(),
                                "missing or malformed accepted-window record")
                        require((row["beat"],row["phase"],row["nominal_window"],row["domain"],row["dimension"])
                                == (str(b),str(p),str(w),str(domain),kind), "unexpected trace row identity")
                        t0,t1 = finite(row["t0_s"]),finite(row["t1_s"])
                        retry,count = index(row["rejected_steps"]),index(row["native_substeps"])
                        require(count > 0 and t0 == previous and t1 > t0
                                and (t1 <= target or same(t1,target)), "invalid accepted interval or native count")
                        if endpoints is None:
                            endpoints = (t0,t1,retry)
                        require(endpoints == (t0,t1,retry),"native clocks/retry counts disagree")
                        totals[domain] += count
                        maxima[domain] = max(maxima[domain],count)
                    previous = endpoints[1]
                    accepted += 1
                    rejected += endpoints[2]
                    require(accepted <= 200000, "accepted window budget exceeded")
                    if same(previous,target):
                        break
    require(next(reader,None) is None,"additional unaccounted accepted windows")
    require(same(previous,cycles*period) and accepted == integer(meta["accepted_steps"],1)
            and rejected == integer(meta["rejected_steps"],0), "trace counters/horizon disagree with native receipt")
    return {"schema":1,"status":"pass","scope":"native accepted-window accounting only; not strict refinement, convergence or literature acceptance",
            "configuration_sha256":sha256(config_bytes),"input_sha256":{k:sha256(v) for k,v in inputs.items()},
            "accepted_macro_steps":accepted,"rejected_steps":rejected,"native_substep_totals":totals,
            "max_native_substeps_per_window":maxima,"converged":meta["converged"]}


def audit(config_bytes, inputs):
    require(set(inputs) == set(NAMES), "exact native discretization input set required")
    config = parse(config_bytes)
    require(type(config["version"]) is int and config["version"] == 1, "unsupported native configuration")
    s, done, meta = config["settings"], parse(inputs["complete.json"]), parse(inputs["periodic.json"])
    require(done.get("status") == "completed" and done.get("mode") == "periodic"
            and done.get("converged") is True and meta.get("converged") is True,
            "incomplete or unconverged native run")
    phases = integer(s["periodic"]["phases"],2)
    period = 60./positive(s["hr"])
    cycles = integer(meta["cycles"],2)
    require(cycles <= integer(s["periodic"]["max_cycles"],1), "native cycle budget exceeded")
    require(integer(meta["phases"],2) == phases and same(positive(meta["period_s"]),period),
            "native period or phase count changed")
    stable = integer(meta["stable_cycles"],1)
    require(stable >= integer(s["periodic"]["consecutive"],1) and stable < cycles
            and meta.get("previous_available") is True, "inconsistent periodic completion metadata")
    nominal = math.ceil((period/phases)/positive(s["macro_dt_s"]))
    require(1 <= nominal <= 10000 and cycles*phases*nominal <= 200000,
            "native window budget exceeded")
    expected_steps = cycles*phases*nominal
    require(integer(meta["accepted_steps"],1) == expected_steps
            and integer(meta["rejected_steps"],0) == 0,
            "strict grid requires exactly one accepted macro window and no retries")
    channels = keyed(table(inputs["periodic_channels.csv"],["channel","kind","abs_tol","junction"]))
    labels = keyed(table(inputs["periodic_labels.csv"],["channel","domain","object","cell","x_m"]))
    mesh, domains = mesh_evidence(config,channels,labels)
    # Stream rows from the raw window CSV; do not create a second large list.
    reader = csv.DictReader(io.StringIO(inputs["periodic_windows.csv"].decode("utf-8"),newline=""),strict=True)
    require(reader.fieldnames == WINDOW_HEADER,"unexpected accepted-window evidence header")
    previous = 0.
    min_h,max_h = math.inf,0.
    for b in range(1,cycles+1):
        for p in range(1,phases+1):
            start = period*((b-1)+(p-1)/phases)
            stop = period*((b-1)+p/phases)
            for w in range(1,nominal+1):
                expected_end = stop if w == nominal else start+(stop-start)*(w/nominal)
                endpoints = None
                for domain,kind in domains.items():
                    row = next(reader,None)
                    require(row is not None and None not in row and None not in row.values(),
                            "missing or malformed accepted-window record")
                    require((row["beat"],row["phase"],row["nominal_window"],row["domain"],row["dimension"])
                            == (str(b),str(p),str(w),str(domain),kind), "unexpected accepted-window identity or order")
                    require(row["rejected_steps"] == "0" and row["native_substeps"] == "1",
                            "hidden retry or subcycling; strict single-substep refinement not qualified")
                    t0,t1 = finite(row["t0_s"]),finite(row["t1_s"])
                    require(t0 == previous and t1 > t0 and same(t1,expected_end),
                            "native accepted clock differs from indexed macro grid")
                    if endpoints is None:
                        endpoints = (t0,t1)
                    require(endpoints == (t0,t1),"native domain clocks disagree")
                h = endpoints[1]-endpoints[0]
                # Check actual interval as well as indexed endpoints; bound only
                # absolute-clock subtraction roundoff, not physical step changes.
                nominal_h = period/phases/nominal
                slack = 32*math.ulp(max(abs(endpoints[1]),nominal_h))
                require(abs(h-nominal_h) <= slack,"actual macro step is not uniform")
                min_h,max_h = min(min_h,h),max(max_h,h)
                previous = endpoints[1]
    require(next(reader,None) is None,"unexpected additional accepted windows")
    require(same(previous,cycles*period),"native integration horizon mismatch")
    mesh_bytes = (json.dumps(mesh,sort_keys=True,indent=2,allow_nan=False)+"\n").encode("utf-8")
    report = {"schema":1,"status":"pass","scope":"strict uniform elastic mesh and single-native-update periodic grid; not waveform/physics acceptance",
              "configuration_sha256":sha256(config_bytes),
              "input_sha256":{k:sha256(v) for k,v in inputs.items()},
              "actual_mesh_sha256":sha256(mesh_bytes),"mesh":mesh,
              "period_s":period,"phases":phases,"cycles":cycles,
              "macro_steps_per_phase":nominal,"accepted_macro_steps":expected_steps,
              "nominal_dt_s":period/phases/nominal,
              "min_accepted_dt_s":min_h,"max_accepted_dt_s":max_h,
              "native_substeps_per_macro":1,"rejected_steps":0,
              "native_domains":domains}
    return report


def read_regular(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("missing or nonregular input: "+str(path))
    return path.read_bytes()


def self_test():
    def j(x):
        return json.dumps(x).encode("utf-8")
    cfg = {"version":1,"settings":{"hr":60,"macro_dt_s":.25,
            "periodic":{"phases":2,"max_cycles":4,"consecutive":1}},
            "domains":[{"dimension":"0d"},{"dimension":"1d","config":{"network":[{"label":"a","L":1.,"M":2}]}}]}
    channels = "channel,kind,abs_tol,junction\n"
    labels = "channel,domain,object,cell,x_m\n"
    for k in range(2):
        for c,kind in (("a","area_m2"),("q","flow_m3_s"),("p","pressure_pa")):
            name = f"d1_a_{c}_{k}"
            channels += f"{name},{kind},1,\n"
            labels += f"{name},1,a,{k},{.25+.5*k}\n"
    windows = ",".join(WINDOW_HEADER)+"\n"
    for b in range(1,3):
        for p in range(1,3):
            for w in range(1,3):
                t0 = (b-1)+(p-1)/2+(w-1)/4
                for d,kind in ((0,"0d"),(1,"1d")):
                    windows += f"{b},{p},{w},{t0},{t0+.25},0,{d},{kind},1\n"
    files = {"complete.json":j({"status":"completed","mode":"periodic","converged":True}),
             "periodic.json":j({"converged":True,"previous_available":True,"stable_cycles":1,
                "cycles":2,"phases":2,"period_s":1,"accepted_steps":8,"rejected_steps":0}),
             "periodic_channels.csv":channels.encode(),"periodic_labels.csv":labels.encode(),
             "periodic_windows.csv":windows.encode()}
    trace = audit_trace(j(cfg),files)
    assert trace["accepted_macro_steps"] == 8 and trace["native_substep_totals"] == {0:8,1:8}
    multirate = dict(files, **{"periodic_windows.csv":windows.replace(",1,1d,1",",1,1d,2",1).encode()})
    assert audit_trace(j(cfg),multirate)["native_substep_totals"][1] == 9
    report = audit(j(cfg),files)
    assert report["accepted_macro_steps"] == 8 and report["mesh"][0]["actual_centres_m"] == [.25,.75]
    def rejects(name,raw):
        changed = dict(files)
        changed[name] = raw
        try:
            audit(j(cfg),changed)
        except ValueError:
            return
        raise AssertionError("invalid native discretization accepted")
    rejects("periodic_windows.csv",windows.replace(",1,1d,1",",1,1d,2",1).encode())
    rejects("periodic_windows.csv",windows.replace(",0,0,0d,1",",1,0,0d,1",1).encode())
    rejects("periodic_windows.csv",windows.replace("0.25,0,1,1d","0.24,0,1,1d",1).encode())
    rejects("periodic_windows.csv",("\n".join(windows.splitlines()[:-1])+"\n").encode())
    rejects("periodic_labels.csv",labels.replace("0,0.25","0,0.24",1).encode())
    rejects("periodic_labels.csv",labels.replace("1,0.75","1,0.74").encode())
    print("manufactured actual mesh, accepted-grid, subcycling and corruption regression passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    elif len(sys.argv) == 4 or (len(sys.argv) == 5 and sys.argv[1] == "--trace-only"):
        trace_only = len(sys.argv) == 5
        config, native, output = map(pathlib.Path,sys.argv[-3:])
        names = ("complete.json","periodic.json","periodic_windows.csv") if trace_only else NAMES
        paths = [config, *(native/k for k in names)]
        require(len({p.resolve() for p in paths}) == len(paths),"aliased discretization inputs")
        require(not output.exists() and not output.is_symlink() and output.resolve() not in {p.resolve() for p in paths},
                "audit receipt must be new and distinct from original evidence")
        verify = audit_trace if trace_only else audit
        report = verify(read_regular(config),{k:read_regular(native/k) for k in names})
        print(write_report(output,report),end="")
    else:
        raise SystemExit("usage: verify_native_discretization.py [--trace-only] effective.json native-directory new-receipt.json")
