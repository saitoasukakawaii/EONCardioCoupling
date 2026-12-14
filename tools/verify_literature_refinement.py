#!/usr/bin/env python3
"""COUPLE-VAL-09: independent space/time refinement of archived waveforms.

Run: python3 tools/verify_literature_refinement.py suite.json audit.json
     python3 tools/verify_literature_refinement.py --self-test

See self_test() for the schema. Five trajectories share one fine/fine run.
All waveforms use a fixed declared phase and the existing SI comparator.
Resolution and case metadata are declarations, not proof of native execution;
retain the actual run configurations, meshes, logs and source revision too.
"""
import csv
import hashlib
import io
import json
import math
import pathlib
import re
import sys
import tempfile

from compare_waveforms import TIME, UNITS, compare, trace

LEVELS = ("space_coarse", "space_medium", "fine", "time_coarse", "time_medium")
METRICS = {"rmse_si", "mae_si", "bias_si", "linf_si",
           "nrmse_peak_to_peak", "integral_error_si_s", "peak_phase_error_s"}


def positive(x):
    if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x <= 0:
        raise ValueError("expected a finite positive number")
    return float(x)


def nonempty(x):
    if not isinstance(x, str) or not x.strip():
        raise ValueError("missing provenance or identifier")
    return x


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def read_bound(root, spec):
    path = (root / nonempty(spec["file"])).resolve()
    data = path.read_bytes()
    if sha256(data) != spec["sha256"]:
        raise ValueError(f"digest mismatch: {path}")
    return path, data


def waveform(root, spec):
    path, data = read_bound(root, spec)
    nonempty(spec["source"])
    # Parse the exact bytes that were hashed, rather than reopening the path.
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig"), newline=""))
    fields = reader.fieldnames
    if not fields or len(fields) != len(set(fields)) or any(not f for f in fields):
        raise ValueError("invalid CSV header")
    rows = list(reader)
    if len(rows) < 2 or any(None in r or None in r.values() for r in rows):
        raise ValueError("invalid CSV row shape")
    origin = spec["phase_origin_s"]
    if isinstance(origin, bool) or not isinstance(origin, (int, float)) or not math.isfinite(origin):
        raise ValueError("invalid phase origin")
    times = [float(r[spec["time_column"]]) * TIME[spec["time_unit"]] - origin for r in rows]
    if not all(map(math.isfinite, times)) or any(b <= a for a, b in zip(times, times[1:])):
        raise ValueError("invalid waveform time grid")
    return path, rows, times, sha256(data)


def ratio(coarse, medium, fine):
    r1, r2 = coarse / medium, medium / fine
    if not (math.isfinite(r1) and math.isfinite(r2) and r1 > 1 and r2 > 1
            and math.isclose(r1, r2, rel_tol=1e-9, abs_tol=0.)):
        raise ValueError("three strictly refined levels with equal ratios required")
    return r2


def convergence(e_cm, e_mf, r, limits):
    minimum = positive(limits["min_order"])
    maximum = positive(limits["max_fine_medium_rmse_si"])
    floor = positive(limits["roundoff_rmse_si"])
    if floor > maximum:
        raise ValueError("roundoff floor exceeds fine-medium tolerance")
    if min(e_cm, e_mf) < 0 or not all(map(math.isfinite, (e_cm, e_mf))):
        raise ValueError("invalid convergence error")
    resolved = e_cm > floor and e_mf > floor
    order = (math.log(e_cm) - math.log(e_mf)) / math.log(r) if resolved else None
    if order is not None and not math.isfinite(order):
        raise ValueError("nonfinite apparent order")
    below = max(e_cm, e_mf) <= floor
    passed = e_mf <= maximum and (below or (resolved and order >= minimum))
    return {"coarse_medium_rmse_si": e_cm, "medium_fine_rmse_si": e_mf,
            "apparent_order": order, "both_below_roundoff_floor": below,
            "ratio": r, "limits": limits, "pass": passed}


def audit(manifest):
    root = manifest.parent
    raw = manifest.read_bytes()
    s = json.loads(raw)
    if s["schema"] != 1:
        raise ValueError("unsupported schema")
    case = nonempty(s["case_id"])
    doi = nonempty(s["reference_doi"])
    revision = s["solver_revision"]
    if not isinstance(revision, str) or not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("exact solver revision required")
    _, config = read_bound(root, s["invariant_configuration"])
    period = positive(s["period_s"])
    if set(s["runs"]) != set(LEVELS):
        raise ValueError("exactly five named trajectories required")
    runs = s["runs"]
    meshes = {k: positive(v["mesh_scale"]) for k, v in runs.items()}
    steps = {k: positive(v["dt_s"]) for k, v in runs.items()}
    if steps["space_coarse"] != steps["space_medium"] or steps["space_medium"] != steps["fine"]:
        raise ValueError("space sweep must hold the time step fixed")
    if meshes["time_coarse"] != meshes["time_medium"] or meshes["time_medium"] != meshes["fine"]:
        raise ValueError("time sweep must hold the mesh scale fixed")
    ratios = {"space": ratio(meshes["space_coarse"], meshes["space_medium"], meshes["fine"]),
              "time": ratio(steps["time_coarse"], steps["time_medium"], steps["fine"])}
    ref = waveform(root, s["reference"])
    data = {k: waveform(root, v) for k, v in runs.items()}
    if len({ref[0], *(v[0] for v in data.values())}) != 6:
        raise ValueError("reference and trajectories must be distinct files")
    results = {}
    kinds = set()
    for ch in s["channels"]:
        name, kind = nonempty(ch["name"]), ch["kind"]
        nonempty(ch["site"])
        if name in results or kind not in UNITS:
            raise ValueError("invalid or duplicate channel")
        kinds.add(kind)
        for mapping in (ch["reference"], ch["simulation"]):
            if isinstance(mapping.get("sign", 1), bool):
                raise ValueError("boolean orientation is invalid")
        values = {k: trace(v[1], ch["simulation"], kind) for k, v in data.items()}
        ref_values = trace(ref[1], ch["reference"], kind)
        fine_metrics = compare(ref[2].copy(), ref_values,
                               data["fine"][2].copy(), values["fine"], period)
        phase_difference = abs(fine_metrics["simulation_peak_phase_s"] -
                               fine_metrics["reference_peak_phase_s"])
        fine_metrics["peak_phase_error_s"] = min(phase_difference, period - phase_difference)
        checks = {}
        required = {"rmse_si"}
        if kind == "flow":
            required.add("integral_error_si_s")
        if not required.issubset(ch["reference_limits"]):
            raise ValueError("missing mandatory waveform RMSE or signed beat volume limit")
        for metric, limit in ch["reference_limits"].items():
            if metric not in METRICS:
                raise ValueError("unsupported reference metric")
            limit = positive(limit)
            value = fine_metrics[metric]
            checks[metric] = {"limit": limit, "pass": value is not None and abs(value) <= limit}
        axes = {}
        for axis in ("space", "time"):
            c, m = axis + "_coarse", axis + "_medium"
            def rmse(a, b):
                return compare(data[a][2].copy(), values[a],
                               data[b][2].copy(), values[b], period)["rmse_si"]
            axes[axis] = convergence(rmse(c, m), rmse(m, "fine"), ratios[axis],
                                     ch["refinement_limits"][axis])
        passed = all(v["pass"] for v in checks.values()) and all(v["pass"] for v in axes.values())
        results[name] = {"kind": kind, "site": ch["site"], "fine_reference_metrics": fine_metrics,
                         "reference_checks": checks, "refinement": axes, "pass": passed}
    if not {"pressure", "flow"}.issubset(kinds):
        raise ValueError("coupling qualification requires pressure AND flow channels")
    return {"schema": 1, "status": "pass" if all(v["pass"] for v in results.values()) else "fail",
            "scope": "archived waveform comparison and apparent refinement order; not proof of native execution",
            "case_id": case, "reference_doi": doi, "solver_revision": revision,
            "manifest_sha256": sha256(raw), "configuration_sha256": sha256(config),
            "reference_sha256": ref[3], "run_sha256": {k: v[3] for k, v in data.items()},
            "mesh_scale": meshes, "dt_s": steps, "period_s": period, "channels": results}


def self_test():
    with tempfile.TemporaryDirectory() as tmp:
        root = pathlib.Path(tmp)
        def bound(name, content):
            p = root / name
            p.write_text(content, encoding="utf-8")
            return {"file": name, "sha256": sha256(p.read_bytes())}
        def wave(name, error):
            spec = bound(name, f"t,p,q\n0,{10+error},{1+error}\n1,{11+error},{2+error}\n")
            return dict(spec, source="manufactured arithmetic only", time_column="t",
                        time_unit="s", phase_origin_s=0)
        s = {"schema": 1, "case_id": "synthetic", "reference_doi": "synthetic:not-published",
             "solver_revision": "a"*40, "period_s": 1.,
             "invariant_configuration": bound("config.json", "{}"),
             "reference": wave("reference.csv", 0.), "runs": {}, "channels": []}
        for k, mesh, dt in (("space_coarse",4,.01), ("space_medium",2,.01), ("fine",1,.01),
                            ("time_coarse",1,.04), ("time_medium",1,.02)):
            s["runs"][k] = dict(wave(k+".csv", .01*mesh**2+100*dt**2), mesh_scale=mesh, dt_s=dt)
        for name, kind, unit, factor in (("p","pressure","Pa",1.), ("q","flow","mL/s",1e-6)):
            limit = {"min_order": 1.99, "max_fine_medium_rmse_si": .031*factor,
                     "roundoff_rmse_si": 1e-12*factor}
            s["channels"].append({"name": name, "kind": kind, "site": "junction-1",
                                  "reference": {"column":name,"unit":unit},
                                  "simulation": {"column":name,"unit":unit},
                                  "reference_limits": dict({"rmse_si": .021*factor},
                                      **({"integral_error_si_s": .021*factor} if kind == "flow" else {})),
                                  "refinement_limits": {"space":limit,"time":limit}})
        manifest = root / "suite.json"
        def run():
            manifest.write_text(json.dumps(s), encoding="utf-8")
            return audit(manifest)
        def rejects():
            try:
                run()
            except ValueError:
                return
            raise AssertionError("invalid evidence accepted")
        good = run()
        assert good["status"] == "pass"
        assert all(abs(a["apparent_order"]-2.)<1e-9 for c in good["channels"].values()
                   for a in c["refinement"].values())
        p_limits = s["channels"][0]["reference_limits"]
        q_limits = s["channels"][1]["reference_limits"]
        s["channels"][0]["reference_limits"] = {"bias_si": 1.}
        rejects()
        s["channels"][0]["reference_limits"] = p_limits
        s["channels"][1]["reference_limits"] = {"rmse_si": 2.1e-8}
        rejects()
        s["channels"][1]["reference_limits"] = dict(q_limits, integral_error_si_s=1e-10)
        assert run()["status"] == "fail"
        s["channels"][1]["reference_limits"] = q_limits
        s["channels"][0]["reference_limits"] = dict(p_limits, peak_phase_error_s=1e-6)
        assert run()["status"] == "pass"
        s["channels"][0]["reference_limits"] = p_limits
        old = s["runs"]["space_medium"]
        s["runs"]["space_medium"] = dict(old, dt_s=.02)
        rejects()
        s["runs"]["space_medium"] = old
        s["channels"].pop()
        rejects()
        s["channels"].append({"name":"q","kind":"flow","site":"junction-1",
                              "reference":{"column":"q","unit":"mL/s"},
                              "simulation":{"column":"q","unit":"mL/s"},
                              "reference_limits":{"rmse_si":2.1e-8,"integral_error_si_s":2.1e-8},
                              "refinement_limits":{"space":{"min_order":1.99,"max_fine_medium_rmse_si":3.1e-8,"roundoff_rmse_si":1e-18},
                                                   "time":{"min_order":1.99,"max_fine_medium_rmse_si":3.1e-8,"roundoff_rmse_si":1e-18}}})
        s["runs"]["space_medium"] = dict(wave("space_medium.csv", .15), mesh_scale=2, dt_s=.01)
        assert run()["status"] == "fail"
        (root / "fine.csv").write_text("tampered", encoding="utf-8")
        rejects()
        lim = {"min_order":1., "max_fine_medium_rmse_si":1e-3, "roundoff_rmse_si":1e-9}
        assert convergence(0.,0.,2.,lim)["pass"]
        assert not convergence(1.,0.,2.,lim)["pass"]
        print("manufactured order-two, independent axes, mandatory waveform/volume limits, peak phase, corrupted evidence and roundoff checks passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    elif len(sys.argv) == 3:
        report = audit(pathlib.Path(sys.argv[1]))
        text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
        pathlib.Path(sys.argv[2]).write_text(text+"\n", encoding="utf-8")
        print(text)
        raise SystemExit(0 if report["status"] == "pass" else 1)
    else:
        raise SystemExit(__doc__)
