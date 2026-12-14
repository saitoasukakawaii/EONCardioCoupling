#!/usr/bin/env python3
"""Prepare and execute five native periodic refinement runs, retaining raw evidence.

This is an execution/archiving layer, not a literature or discretization audit.
The original reference and predeclared protocol are frozen before any run.
"""
import argparse
import copy
import hashlib
import json
import math
import pathlib
import re
import shutil
import subprocess
import tempfile
import sys

from verify_literature_refinement import (LEVELS, nonempty, positive, read_bound,
    reject_constant, sha256, unique_object, write_report)

INPUTS = {"fine_configuration": "fine-input.json", "reference": "reference.raw",
          "protocol": "protocol.json"}
REQUIRED = {"complete.json", "periodic.json", "periodic_previous.csv",
            "periodic_last.csv", "periodic_channels.csv", "periodic_labels.csv",
            "periodic_history.csv"}
FACTORS = {"space_coarse": (2, 0), "space_medium": (1, 0), "fine": (0, 0),
           "time_coarse": (0, 2), "time_medium": (0, 1)}


def json_data(raw):
    return json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_constant)


def canonical(obj):
    return (json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("utf-8")


def integer(x, minimum):
    if type(x) is not int or x < minimum:
        raise ValueError("invalid integer configuration")
    return x


def digest_file(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"not a regular archive file: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def check_digest(value):
    if not isinstance(value, str) or not re.fullmatch(r"[0-9a-f]{64}", value):
        raise ValueError("canonical SHA-256 required")
    return value


def plan_inputs(spec_raw, data):
    s = json_data(spec_raw)
    if type(s["schema"]) is not int or s["schema"] != 1:
        raise ValueError("unsupported batch specification")
    if set(s) != {"schema", "case_id", "reference_doi", "source_revisions",
                  "executable_sha256", "space_ratio", "time_ratio", "inputs"}:
        raise ValueError("incomplete or unexpected batch specification")
    case, doi = nonempty(s["case_id"]), nonempty(s["reference_doi"])
    revisions = s["source_revisions"]
    if set(revisions) != {"coupling", "cardio0d", "cardio1d"} or any(
            not isinstance(v, str) or not re.fullmatch(r"[0-9a-f]{40}", v)
            for v in revisions.values()):
        raise ValueError("three exact source revisions required")
    exe = check_digest(s["executable_sha256"])
    rs, rt = integer(s["space_ratio"], 2), integer(s["time_ratio"], 2)
    if rs > 16 or rt > 16:
        raise ValueError("refinement ratio exceeds supported budget")
    if set(s["inputs"]) != set(INPUTS) or set(data) != set(INPUTS):
        raise ValueError("missing batch inputs")
    for k, raw in data.items():
        if not raw or sha256(raw) != check_digest(s["inputs"][k]["sha256"]):
            raise ValueError("missing or changed registered input: "+k)
    protocol = json_data(data["protocol"])
    if not isinstance(protocol, dict) or not protocol:
        raise ValueError("predeclared observation/acceptance protocol must be a nonempty JSON object")
    base = json_data(data["fine_configuration"])
    if type(base["version"]) is not int or base["version"] != 1:
        raise ValueError("unsupported native manifest version")
    settings = base["settings"]
    periodic = settings["periodic"]
    phases = integer(periodic["phases"], 2)
    if phases > 512:
        raise ValueError("native periodic phase budget")
    period = 60./positive(settings["hr"])
    phase_dt = positive(period/phases)
    macro = positive(settings["macro_dt_s"])
    zero = positive(settings["max_0d_dt_s"])
    fine_count = math.ceil(phase_dt/macro)
    if fine_count < rt**2 or fine_count % rt**2:
        raise ValueError("fine nominal macro count per phase must be divisible by time_ratio**2")
    if fine_count > 10000 or phases*fine_count*integer(periodic["max_cycles"],1) > 200000:
        raise ValueError("native periodic step budget")
    if not isinstance(base["domains"], list) or not base["domains"]:
        raise ValueError("invalid native domain list")
    kinds = {d["dimension"] for d in base["domains"]}
    if not {"0d", "1d"}.issubset(kinds) or not kinds.issubset({"0d", "1d", "storage"}):
        raise ValueError("batch requires native 0D and native 1D domains")
    configs, records = {}, {}
    for level in LEVELS:
        sp, tm = FACTORS[level]
        sf, tf = rs**sp, rt**tm
        cfg = copy.deepcopy(base)
        controls = cfg["settings"]
        controls["macro_dt_s"] = positive(macro*tf)
        controls["max_0d_dt_s"] = positive(zero*tf)
        count = math.ceil(phase_dt/controls["macro_dt_s"])
        if count != fine_count//tf:
            raise ValueError("native ceil-based macro grid does not match requested ratio")
        mesh = []
        for i, domain in enumerate(cfg["domains"]):
            if domain["dimension"] != "1d":
                continue
            vessels = domain["config"]["network"]
            if not isinstance(vessels, list) or not vessels:
                raise ValueError("native 1D network must be an explicit vessel list")
            seen = set()
            for vessel in vessels:
                label = nonempty(vessel["label"])
                if label in seen:
                    raise ValueError("duplicate vessel label within domain")
                seen.add(label)
                m = integer(vessel["M"], 2)
                if m % (rs**2) or m//(rs**2) < 2:
                    raise ValueError("fine cells must be divisible by space_ratio**2, with >=2 coarse cells")
                length = positive(vessel["L"])
                vessel["M"] = m//sf
                mesh.append({"domain": i, "vessel": label, "cells": vessel["M"],
                             "length_m": length, "nominal_dx_m": length/vessel["M"]})
        raw = canonical(cfg)
        configs[level] = raw
        records[level] = {"configuration_sha256": sha256(raw), "mesh_scale": sf,
                          "nominal_dt_s": phase_dt/count,
                          "macro_dt_cap_s": controls["macro_dt_s"],
                          "max_0d_dt_s": controls["max_0d_dt_s"],
                          "nominal_macro_steps_per_phase": count,
                          "declared_mesh": mesh}
    return {"schema": 1, "case_id": case, "reference_doi": doi,
            "source_revisions": revisions, "executable_sha256": exe,
            "specification_sha256": sha256(spec_raw),
            "input_sha256": {k: sha256(v) for k,v in data.items()},
            "period_s": period, "phases": phases, "levels": records,
            "scope": "predeclared nominal refinement controls; actual native mesh and integration steps require independent audit"}, configs


def prepare(spec_path, archive):
    if archive.exists() or archive.is_symlink():
        raise ValueError("archive directory must be new")
    raw = spec_path.read_bytes()
    s = json_data(raw)
    if set(s["inputs"]) != set(INPUTS):
        raise ValueError("unexpected registered input set")
    inputs = {k: read_bound(spec_path.parent, s["inputs"][k]) for k in INPUTS}
    if len({spec_path.resolve(), *(p for p,_ in inputs.values())}) != len(INPUTS)+1:
        raise ValueError("registered inputs must be distinct")
    data = {k: v[1] for k,v in inputs.items()}
    plan, configs = plan_inputs(raw, data)
    stage = pathlib.Path(tempfile.mkdtemp(prefix=".batch-", dir=archive.parent))
    try:
        (stage/"specification.json").write_bytes(raw)
        for k, name in INPUTS.items():
            (stage/name).write_bytes(data[k])
        (stage/"plan.json").write_bytes(canonical(plan))
        (stage/"configurations").mkdir()
        for level, cfg in configs.items():
            (stage/"configurations"/(level+".json")).write_bytes(cfg)
        (stage/"runs").mkdir()
        if archive.exists() or archive.is_symlink():
            raise ValueError("archive directory already exists")
        stage.rename(archive)
    finally:
        if stage.exists():
            shutil.rmtree(stage)
    return plan


def archive_file(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("missing or nonregular archive member: "+str(path))
    return path.read_bytes()


def load_plan(archive):
    spec = archive_file(archive/"specification.json")
    data = {k: archive_file(archive/name) for k,name in INPUTS.items()}
    plan, configs = plan_inputs(spec, data)
    raw = archive_file(archive/"plan.json")
    if raw != canonical(plan):
        raise ValueError("prepared plan differs from registered inputs")
    for level, cfg in configs.items():
        if archive_file(archive/"configurations"/(level+".json")) != cfg:
            raise ValueError("prepared effective configuration changed: "+level)
    return plan, sha256(raw)


def output_hashes(out):
    if out.is_symlink() or not out.is_dir():
        raise ValueError("missing native output directory")
    return {p.name: digest_file(p) for p in sorted(out.iterdir())}


def check_completion(out, hashes):
    if not REQUIRED.issubset(hashes):
        raise ValueError("incomplete native periodic output set")
    done = json_data(archive_file(out/"complete.json"))
    meta = json_data(archive_file(out/"periodic.json"))
    if (done.get("status") != "completed" or done.get("mode") != "periodic"
            or done.get("converged") is not True or meta.get("converged") is not True
            or meta.get("previous_available") is not True):
        raise ValueError("native periodic execution did not produce a converged complete beat pair")


def run_batch(archive, executable, timeout, execute=subprocess.run):
    archive = archive.resolve()
    executable = executable.resolve(strict=True)
    timeout = positive(timeout)
    plan, plan_hash = load_plan(archive)
    runs_dir = archive/"runs"
    if runs_dir.is_symlink() or not runs_dir.is_dir():
        raise ValueError("invalid run directory")
    records = {}
    for level in LEVELS:
        if digest_file(executable) != plan["executable_sha256"]:
            raise ValueError("native executable does not match preregistered SHA-256")
        cfg = archive/"configurations"/(level+".json")
        cfg_hash = plan["levels"][level]["configuration_sha256"]
        if digest_file(cfg) != cfg_hash:
            raise ValueError("effective configuration changed before execution")
        run = runs_dir/level
        out, log, receipt = run/"native", run/"execution.log", run/"run_receipt.json"
        identity = {"schema": 1, "level": level, "plan_sha256": plan_hash,
                    "configuration_sha256": cfg_hash,
                    "executable_sha256": plan["executable_sha256"]}
        if run.exists() or run.is_symlink():
            if run.is_symlink() or not run.is_dir():
                raise ValueError("invalid existing run directory")
            previous = json_data(archive_file(receipt))
            if (any(previous.get(k) != v for k,v in identity.items())
                    or previous.get("status") != "completed"
                    or type(previous.get("exit_code")) is not int or previous["exit_code"] != 0
                    or previous.get("log_sha256") != digest_file(log)
                    or previous.get("output_sha256") != output_hashes(out)):
                raise ValueError("existing run is failed, partial or altered; preserve it and use a new archive")
            check_completion(out, previous["output_sha256"])
            records[level] = previous
            continue
        run.mkdir()
        code, reason, hashes = None, None, {}
        try:
            with log.open("xb") as stream:
                stream.write(("native execution level="+level+"\n").encode("utf-8"))
                stream.flush()
                result = execute([str(executable), str(cfg), str(out)], cwd=run,
                                 stdout=stream, stderr=subprocess.STDOUT,
                                 timeout=timeout, check=False)
                code = result.returncode
            if type(code) is not int or code != 0:
                raise ValueError("native executable returned nonzero status")
            if digest_file(cfg) != cfg_hash or digest_file(executable) != plan["executable_sha256"]:
                raise ValueError("configuration or executable changed during native run")
            hashes = output_hashes(out)
            check_completion(out, hashes)
        except (OSError, subprocess.TimeoutExpired, ValueError, KeyError, TypeError) as exc:
            reason = str(exc)
            if out.is_dir() and not out.is_symlink():
                try:
                    hashes = output_hashes(out)
                except (ValueError, OSError):
                    pass
        result = dict(identity, status="completed" if reason is None else "failed",
                      exit_code=code, output_sha256=hashes,
                      log_sha256=digest_file(log) if log.is_file() else None,
                      failure=reason)
        write_report(receipt, result)
        if reason is not None:
            raise ValueError("run "+level+" failed; raw evidence retained: "+reason)
        records[level] = result
    report = {"schema": 1, "status": "completed", "plan_sha256": plan_hash,
              "runs": {k: digest_file(runs_dir/k/"run_receipt.json") for k in LEVELS},
              "scope": "five completed native periodic outputs; no independent numerical or literature acceptance"}
    write_report(archive/"batch_receipt.json", report)
    return report


def self_test():
    with tempfile.TemporaryDirectory() as temp:
        root = pathlib.Path(temp)
        exe = root/"fake-executable"
        exe.write_bytes(b"manufactured test, never executed")
        fine = {"version":1,"settings":{"hr":60.,"macro_dt_s":1./64.,
                "max_0d_dt_s":1./128.,"periodic":{"phases":4,"max_cycles":10}},
                "domains":[{"dimension":"0d","config":{}},
                           {"dimension":"1d","config":{"network":[
                               {"label":"a","M":32,"L":.2},{"label":"b","M":16,"L":.1}]}}],
                "junctions":[]}
        spec = {"schema":1,"case_id":"manufactured-not-literature","reference_doi":"synthetic",
                "source_revisions":{"coupling":"a"*40,"cardio0d":"b"*40,"cardio1d":"c"*40},
                "executable_sha256":digest_file(exe),"space_ratio":2,"time_ratio":2,"inputs":{}}
        for k, raw in (("fine_configuration",canonical(fine)),
                       ("reference",b"manufactured reference"),
                       ("protocol",canonical({"test_only":True}))):
            path = root/(k+".raw")
            path.write_bytes(raw)
            spec["inputs"][k] = {"file":path.name,"sha256":sha256(raw)}
        source = root/"spec.json"
        source.write_bytes(canonical(spec))
        archive = root/"archive"
        plan = prepare(source, archive)
        assert plan["levels"]["space_coarse"]["declared_mesh"][0]["cells"] == 8
        assert plan["levels"]["time_coarse"]["nominal_macro_steps_per_phase"] == 4
        assert plan["levels"]["time_medium"]["declared_mesh"] == plan["levels"]["fine"]["declared_mesh"]
        called = []
        def fake(command, **kwargs):
            called.append(command)
            out = pathlib.Path(command[2])
            out.mkdir()
            for name in REQUIRED:
                (out/name).write_text("manufactured\n", encoding="utf-8")
            (out/"complete.json").write_bytes(canonical({"status":"completed","mode":"periodic","converged":True}))
            (out/"periodic.json").write_bytes(canonical({"converged":True,"previous_available":True}))
            kwargs["stdout"].write(b"manufactured log\n")
            return subprocess.CompletedProcess(command,0)
        assert run_batch(archive,exe,5,fake)["status"] == "completed"
        assert len(called) == 5
        assert run_batch(archive,exe,5,fake)["status"] == "completed" and len(called) == 5
        def rejects(fn):
            try:
                fn()
            except ValueError:
                return
            raise AssertionError("invalid batch accepted")
        cfg = archive/"configurations"/"fine.json"
        original = cfg.read_bytes()
        cfg.write_bytes(b"changed")
        rejects(lambda: run_batch(archive,exe,5,fake))
        cfg.write_bytes(original)
        (archive/"runs"/"fine"/"native"/"periodic_last.csv").write_bytes(b"tampered")
        rejects(lambda: run_batch(archive,exe,5,fake))
        assert len(called) == 5
        failed = root/"failed"
        prepare(source,failed)
        def bad(command,**kwargs):
            fake(command,**kwargs)
            (pathlib.Path(command[2])/"complete.json").write_bytes(canonical(
                {"status":"completed","mode":"periodic","converged":False}))
            return subprocess.CompletedProcess(command,0)
        rejects(lambda: run_batch(failed,exe,5,bad))
        assert json_data((failed/"runs"/LEVELS[0]/"run_receipt.json").read_bytes())["status"] == "failed"
        before = len(called)
        rejects(lambda: run_batch(failed,exe,5,fake))
        assert len(called) == before
        print("manufactured batch planning, execution archive, resume, tamper and nonconvergence tests passed")


def main():
    if sys.argv[1:] == ["--self-test"]:
        self_test()
        return
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    p = sub.add_parser("prepare")
    p.add_argument("specification",type=pathlib.Path)
    p.add_argument("archive",type=pathlib.Path)
    r = sub.add_parser("run")
    r.add_argument("archive",type=pathlib.Path)
    r.add_argument("--executable",required=True,type=pathlib.Path)
    r.add_argument("--timeout",type=float,required=True,help="seconds per native run")
    args = parser.parse_args()
    report = prepare(args.specification,args.archive) if args.command == "prepare" else run_batch(
        args.archive,args.executable,args.timeout)
    print(json.dumps(report,sort_keys=True,indent=2,allow_nan=False))


if __name__ == "__main__":
    main()
