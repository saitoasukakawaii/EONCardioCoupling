#!/usr/bin/env python3
"""COUPLE-VAL-09: independent space/time refinement of archived waveforms.

Run: python3 tools/verify_literature_refinement.py suite.json audit.json
     python3 tools/verify_literature_refinement.py --self-test

See self_test() for the schema. Five trajectories share one fine/fine run.
All waveforms use a fixed declared phase and the existing SI comparator.
Schema 1 checks archived waveform arithmetic only. Schema 2 additionally binds
per-run effective configurations, meshes and logs, with pinned source revisions.
Neither schema proves that the declared native execution actually occurred.
"""
import csv
import hashlib
import io
import json
import math
import os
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


def unique_object(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate manifest key: {key}")
        obj[key] = value
    return obj


def reject_constant(value):
    raise ValueError(f"non-JSON numeric constant: {value}")


def read_bound(root, spec):
    root = root.resolve()
    relative = pathlib.Path(nonempty(spec["file"]))
    if relative.is_absolute() or ".." in relative.parts or relative.anchor:
        raise ValueError("evidence path must be archive-relative without parent traversal")
    path = (root / relative).resolve()
    try:
        path.relative_to(root)
    except ValueError:
        raise ValueError("evidence path escapes archive") from None
    digest = spec["sha256"]
    if not isinstance(digest, str) or not re.fullmatch(r"[0-9a-f]{64}", digest):
        raise ValueError("canonical lowercase SHA-256 required")
    if not path.is_file():
        raise ValueError("evidence path is not a regular file")
    data = path.read_bytes()
    if sha256(data) != digest:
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


def native_evidence(root, suite, runs, occupied):
    """Bind actual archive members; metadata remains declarative, not attested."""
    revisions = suite["source_revisions"]
    if set(revisions) != {"coupling", "cardio0d", "cardio1d"} or any(
            not isinstance(v, str) or not re.fullmatch(r"[0-9a-f]{40}", v)
            for v in revisions.values()):
        raise ValueError("exact coupling, cardio0d and cardio1d source revisions required")
    if revisions["coupling"] != suite["solver_revision"]:
        raise ValueError("coupling revision disagrees with solver revision")

    mesh_paths = set()
    configs = set()
    records = {}
    for level in LEVELS:
        evidence = runs[level]["native_evidence"]
        if set(evidence) != {"effective_configuration", "mesh", "execution_log", "exit_code"}:
            raise ValueError("incomplete or unknown native evidence fields")
        if type(evidence["exit_code"]) is not int or evidence["exit_code"] != 0:
            raise ValueError("declared native run did not exit successfully")
        record = {"exit_code": 0}
        for role in ("effective_configuration", "mesh", "execution_log"):
            path, raw = read_bound(root, evidence[role])
            if not raw:
                raise ValueError(f"empty native evidence: {level}/{role}")
            digest = sha256(raw)
            if path in occupied or (role != "mesh" and path in mesh_paths):
                raise ValueError("native evidence aliases another archive role")
            if role == "mesh":
                mesh_paths.add(path)
            else:
                occupied.add(path)
            if role == "effective_configuration":
                if digest in configs:
                    raise ValueError("effective configurations must distinguish each resolution")
                configs.add(digest)
            record[role + "_sha256"] = digest
        records[level] = record

    def mesh(level):
        return records[level]["mesh_sha256"]

    if len({mesh("space_coarse"), mesh("space_medium"), mesh("fine")}) != 3:
        raise ValueError("space sweep requires three distinct archived mesh definitions")
    if mesh("time_coarse") != mesh("fine") or mesh("time_medium") != mesh("fine"):
        raise ValueError("time sweep requires the identical archived fine mesh")
    occupied.update(mesh_paths)
    return {"source_revisions": revisions, "runs": records,
            "scope": "archive byte binding and declared successful exits; not execution attestation"}


def audit(manifest, output=None):
    root = manifest.parent.resolve()
    raw = manifest.read_bytes()
    s = json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_constant)
    if type(s["schema"]) is not int or s["schema"] not in (1, 2):
        raise ValueError("unsupported schema")
    case = nonempty(s["case_id"])
    doi = nonempty(s["reference_doi"])
    revision = s["solver_revision"]
    if not isinstance(revision, str) or not re.fullmatch(r"[0-9a-f]{40}", revision):
        raise ValueError("exact solver revision required")
    config_path, config = read_bound(root, s["invariant_configuration"])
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
    evidence_paths = {manifest.resolve(), config_path, ref[0], *(v[0] for v in data.values())}
    if len(evidence_paths) != 8:
        raise ValueError("manifest, configuration, reference and trajectories must be distinct files")
    native = native_evidence(root, s, runs, evidence_paths) if s["schema"] == 2 else None
    if output is not None and output.resolve() in evidence_paths:
        raise ValueError("audit output must not replace input evidence")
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
    report = {"schema": s["schema"], "status": "pass" if all(v["pass"] for v in results.values()) else "fail",
            "scope": "archived waveform comparison and apparent refinement order; not proof of native execution",
            "case_id": case, "reference_doi": doi, "solver_revision": revision,
            "manifest_sha256": sha256(raw), "configuration_sha256": sha256(config),
            "reference_sha256": ref[3], "run_sha256": {k: v[3] for k, v in data.items()},
            "mesh_scale": meshes, "dt_s": steps, "period_s": period, "channels": results}
    if native is not None:
        report["native_evidence"] = native
    return report


def write_report(output, report):
    """Publish a complete receipt or leave the previous output untouched."""
    payload = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", newline="\n",
                                         dir=output.parent, delete=False) as stream:
            temporary = pathlib.Path(stream.name)
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, output)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    return payload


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
        # Exact-byte input faults: nested/root duplicates, non-JSON constants,
        # bool schema, escaped paths, aliases, invalid hashes and output collision.
        def reject_call(call):
            try:
                call()
            except ValueError:
                return
            raise AssertionError("invalid archive accepted")
        valid_raw = json.dumps(s)
        for invalid in (
            valid_raw.replace('"schema": 1', '"schema": 1, "schema": 1', 1),
            valid_raw.replace('"mesh_scale": 4', '"mesh_scale": 4, "mesh_scale": 4', 1),
            valid_raw.replace('"schema": 1', '"schema": true', 1),
            valid_raw.replace('"period_s": 1.0', '"period_s": NaN', 1),
        ):
            assert invalid != valid_raw
            manifest.write_text(invalid, encoding="utf-8")
            reject_call(lambda: audit(manifest))
        manifest.write_text(valid_raw, encoding="utf-8")
        original_ref = s["reference"]
        s["reference"] = dict(original_ref, file=str((root / original_ref["file"]).resolve()))
        rejects()
        s["reference"] = dict(original_ref, file="../" + root.name + "/" + original_ref["file"])
        rejects()
        s["reference"] = dict(original_ref, sha256=original_ref["sha256"].upper())
        rejects()
        s["reference"] = original_ref
        original_config = s["invariant_configuration"]
        s["invariant_configuration"] = original_ref
        rejects()
        s["invariant_configuration"] = original_config
        with tempfile.TemporaryDirectory(dir=root.parent) as external:
            outside = pathlib.Path(external) / "outside.csv"
            outside.write_bytes((root / original_ref["file"]).read_bytes())
            link = root / "escape.csv"
            try:
                link.symlink_to(outside)
            except (OSError, NotImplementedError):
                pass  # Symlink creation may require privileges on Windows.
            else:
                s["reference"] = dict(original_ref, file=link.name)
                rejects()
                s["reference"] = original_ref
        assert run()["status"] == "pass"
        for input_path in (manifest, root / original_config["file"], root / original_ref["file"],
                           root / s["runs"]["fine"]["file"]):
            original_bytes = input_path.read_bytes()
            reject_call(lambda: audit(manifest, input_path))
            assert input_path.read_bytes() == original_bytes
        receipt = root / "receipt.json"
        write_report(receipt, good)
        assert json.loads(receipt.read_text(encoding="utf-8")) == good
        original_receipt = receipt.read_bytes()
        reject_call(lambda: write_report(receipt, {"bad": float("nan")}))
        assert receipt.read_bytes() == original_receipt
        # Schema 2 binds exact per-run evidence without promoting it to proof
        # of execution. The original schema 1 remains supported.
        assert good["schema"] == 1 and "native_evidence" not in good
        s["schema"] = 2
        s["source_revisions"] = {"coupling": "a"*40, "cardio0d": "b"*40,
                                 "cardio1d": "c"*40}
        mesh_specs = {k: bound(k+".mesh", k) for k in
                      ("space_coarse", "space_medium", "fine")}
        for level, spec in s["runs"].items():
            spec["native_evidence"] = {
                "effective_configuration": bound(level+".config",
                    json.dumps({"mesh_scale": spec["mesh_scale"], "dt_s": spec["dt_s"]})),
                "mesh": mesh_specs[level if level in mesh_specs else "fine"],
                "execution_log": bound(level+".log", "manufactured run record: "+level),
                "exit_code": 0}
        native_report = run()
        assert native_report["status"] == "pass" and native_report["schema"] == 2
        assert native_report["native_evidence"]["runs"]["fine"]["mesh_sha256"] == mesh_specs["fine"]["sha256"]
        fine = s["runs"]["fine"]["native_evidence"]
        time = s["runs"]["time_coarse"]["native_evidence"]
        space = s["runs"]["space_coarse"]["native_evidence"]
        for bad in (True, 1, -1, "0"):
            fine["exit_code"] = bad
            rejects()
        fine["exit_code"] = 0
        s["source_revisions"]["coupling"] = "d"*40
        rejects()
        s["source_revisions"]["coupling"] = "a"*40
        original_mesh = time["mesh"]
        time["mesh"] = mesh_specs["space_coarse"]
        rejects()
        time["mesh"] = original_mesh
        original_mesh = space["mesh"]
        space["mesh"] = mesh_specs["fine"]
        rejects()
        space["mesh"] = original_mesh
        original_config = time["effective_configuration"]
        time["effective_configuration"] = fine["effective_configuration"]
        rejects()
        time["effective_configuration"] = bound("copied.config",
            (root / fine["effective_configuration"]["file"]).read_text(encoding="utf-8"))
        rejects()
        time["effective_configuration"] = original_config
        original_log = time["execution_log"]
        time["execution_log"] = s["runs"]["fine"]
        rejects()
        time["execution_log"] = bound("empty.log", "")
        rejects()
        time["execution_log"] = original_log
        log_path = root / original_log["file"]
        log_bytes = log_path.read_bytes()
        log_path.write_bytes(b"tampered")
        rejects()
        log_path.write_bytes(log_bytes)
        assert run()["status"] == "pass"
        reject_call(lambda: audit(manifest, log_path))
        reject_call(lambda: audit(manifest, root / mesh_specs["fine"]["file"]))
        assert log_path.read_bytes() == log_bytes
        s["schema"] = 1
        del s["source_revisions"]
        for spec in s["runs"].values():
            del spec["native_evidence"]
        assert run()["status"] == "pass"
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
        print("manufactured refinement, waveform/volume limits, peak phase, strict archive, native evidence, atomic receipt and corrupted evidence checks passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    elif len(sys.argv) == 3:
        output = pathlib.Path(sys.argv[2])
        report = audit(pathlib.Path(sys.argv[1]), output)
        print(write_report(output, report), end="")
        raise SystemExit(0 if report["status"] == "pass" else 1)
    else:
        raise SystemExit(__doc__)
