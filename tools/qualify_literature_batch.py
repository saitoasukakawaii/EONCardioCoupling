#!/usr/bin/env python3
"""Assemble and independently qualify a completed five-run literature archive.

Never executes the solver. Publish a new self-contained evidence bundle,
including numerical failures; malformed evidence cannot produce a pass.
"""
import argparse
import json
import math
import pathlib
import shutil
import sys
import tempfile

from compare_waveforms import TIME, UNITS, compare, trace
from verify_literature_refinement import (LEVELS, METRICS, audit as refine_audit,
    nonempty, positive, sha256, waveform, write_report)
from run_literature_batch import (INPUTS, archive_file, canonical, check_completion,
    digest_file, json_data, load_plan, output_hashes)
from verify_native_discretization import NAMES, audit as grid_audit
from export_periodic_waveforms import ROLES, UNITS as NATIVE_UNITS, export
from audit_multiscale_periodic import audit as periodic_audit

RAW_NAMES = dict(zip(ROLES, ("complete.json", "periodic.json",
    "periodic_previous.csv", "periodic_last.csv", "periodic_channels.csv",
    "periodic_labels.csv")))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bound(path, root, digest=None):
    return {"file": path.relative_to(root).as_posix(),
            "sha256": digest_file(path) if digest is None else digest}


def orientation(spec, kind):
    sign = spec.get("sign", 1)
    require(type(sign) is int and sign in (-1,1) and (kind == "flow" or sign == 1),
            "invalid registered flow orientation")
    return sign


def protocol(plan, root):
    p = json_data(archive_file(root/"protocol.json"))
    require(set(p) == {"schema","period_s","reference","source_build","observations"}
            and type(p["schema"]) is int and p["schema"] == 1, "invalid qualification protocol")
    require(positive(p["period_s"]) == plan["period_s"], "registered period differs from batch")
    nonempty(p["source_build"])
    ref = p["reference"]
    require(set(ref) == {"source","time_column","time_unit","phase_origin_s"},
            "invalid registered reference waveform metadata")
    nonempty(ref["source"]); nonempty(ref["time_column"])
    require(ref["time_unit"] in TIME and type(ref["phase_origin_s"]) in (int,float)
            and math.isfinite(ref["phase_origin_s"]), "invalid registered time convention")
    obs, channels, seen = [], [], set()
    require(isinstance(p["observations"],list), "observations must be a list")
    for ch in p["observations"]:
        fields = {"name","kind","domain","object","site","reference","simulation_sign",
                  "reference_limits","refinement_limits"}
        require(set(ch) in (fields, fields|{"x_m"}), "unknown or missing registered observation fields")
        name, kind = nonempty(ch["name"]), ch["kind"]
        require(name != "phase_s" and name not in seen and kind in NATIVE_UNITS,
                "duplicate or invalid registered observation")
        seen.add(name)
        nonempty(ch["object"]); nonempty(ch["site"])
        require(type(ch["domain"]) is int and ch["domain"] >= 0, "invalid observation domain")
        if "x_m" in ch:
            x = ch["x_m"]
            require(type(x) in (int,float) and math.isfinite(x) and x >= 0, "invalid observation coordinate")
        reference = ch["reference"]
        require(set(reference) in ({"column","unit"},{"column","unit","sign"})
                and reference["unit"] in UNITS[kind], "invalid registered reference channel")
        nonempty(reference["column"])
        orientation(reference,kind)
        sign = orientation({"sign":ch["simulation_sign"]},kind)
        limits = ch["reference_limits"]
        required = {"rmse_si"} | ({"integral_error_si_s"} if kind=="flow" else set())
        require(required.issubset(limits) and set(limits).issubset(METRICS),
                "missing or unsupported registered reference limits")
        for value in limits.values():
            positive(value)
        refinement = ch["refinement_limits"]
        require(set(refinement)=={"space","time"}, "both refinement axes required")
        for limit in refinement.values():
            require(set(limit)=={"min_order","max_fine_medium_rmse_si","roundoff_rmse_si"},
                    "invalid refinement limits")
            for value in limit.values():
                positive(value)
            require(limit["roundoff_rmse_si"] <= limit["max_fine_medium_rmse_si"],
                    "roundoff floor exceeds registered tolerance")
        obs.append({k:ch[k] for k in ("name","kind","domain","object","site","x_m") if k in ch})
        channels.append({"name":name,"kind":kind,"site":ch["site"],"reference":reference,
                         "simulation":{"column":name,"unit":NATIVE_UNITS[kind],"sign":sign},
                         "reference_limits":limits,"refinement_limits":refinement})
    require({"pressure","flow"}.issubset({c["kind"] for c in channels}), "pressure and flow are mandatory")
    reference = dict(ref, **bound(root/"reference.raw",root))
    _, rows, times, _ = waveform(root,reference)
    # Check the original waveform coverage, units and declared columns even
    # before running the batch. No fitted phase, offset or amplitude.
    for ch in channels:
        values = trace(rows,ch["reference"],ch["kind"])
        compare(times.copy(),values,times.copy(),values,plan["period_s"])
    fine = json_data(archive_file(root/"fine-input.json"))
    for o in obs:
        require(o["domain"] < len(fine["domains"]), "observation domain out of bounds")
        domain = fine["domains"][o["domain"]]
        if "x_m" in o:
            require(domain["dimension"] == "1d", "physical coordinate requires native 1D domain")
            vessels = [v for v in domain["config"]["network"] if v["label"] == o["object"]]
            require(len(vessels)==1, "unmapped or ambiguous registered vessel")
            v = vessels[0]
            coarse = plan["levels"]["space_coarse"]["mesh_scale"]
            dx = v["L"]/(v["M"]//coarse)
            require(dx/2 <= o["x_m"] <= v["L"]-dx/2,
                    "observation outside coarsest cell-centre support")
        else:
            require(domain["dimension"] in ("0d","storage") and o["kind"] != "area",
                    "lumped observation requires a lumped domain")
    return reference, obs, channels


def copy_checked(src, dst, expected=None):
    require(not src.is_symlink() and src.is_file(), "missing or nonregular source: "+str(src))
    dst.parent.mkdir(parents=True,exist_ok=True)
    require(not dst.exists() and not dst.is_symlink(), "duplicate evidence destination")
    # Verify the exact copied bytes, not a hash from an earlier read.
    shutil.copyfile(src,dst)
    value = digest_file(dst)
    require(expected is None or value == expected, "copied evidence digest mismatch: "+str(src))
    return value


def snapshot(source, dest, plan, plan_hash):
    for name in ("specification.json","plan.json",*INPUTS.values()):
        copy_checked(source/name,dest/name)
    for level in LEVELS:
        name = pathlib.Path("configurations")/(level+".json")
        copy_checked(source/name,dest/name,plan["levels"][level]["configuration_sha256"])
    require(load_plan(dest)==(plan,plan_hash),"copied preregistration does not match source")
    batch_hash = copy_checked(source/"batch_receipt.json",dest/"batch_receipt.json")
    batch = json_data(archive_file(dest/"batch_receipt.json"))
    require(type(batch["schema"]) is int and batch["schema"] == 1
            and batch["status"]=="completed" and batch["plan_sha256"]==plan_hash
            and set(batch["runs"])==set(LEVELS), "missing or mismatched completed batch receipt")
    require(not (source/"runs").is_symlink(),"aliased run directory")
    for level in LEVELS:
        src,dst = source/"runs"/level,dest/"runs"/level
        require(not src.is_symlink() and src.is_dir(),"missing original run directory")
        copy_checked(src/"run_receipt.json",dst/"run_receipt.json",batch["runs"][level])
        r = json_data(archive_file(dst/"run_receipt.json"))
        require(type(r["schema"]) is int and r["schema"]==1 and r["level"]==level
                and r["status"]=="completed" and type(r["exit_code"]) is int and r["exit_code"]==0
                and r["plan_sha256"]==plan_hash and r["configuration_sha256"]==plan["levels"][level]["configuration_sha256"]
                and r["executable_sha256"]==plan["executable_sha256"],"mismatched native run receipt")
        copy_checked(src/"execution.log",dst/"execution.log",r["log_sha256"])
        hashes = output_hashes(src/"native")
        require(hashes==r["output_sha256"],"changed raw native output set: "+level)
        for name,digest in hashes.items():
            copy_checked(src/"native"/name,dst/"native"/name,digest)
        require(output_hashes(dst/"native")==hashes,"copied raw output set mismatch")
        check_completion(dst/"native",hashes)
    return batch_hash


def crosscheck_grid(plan, level, grid, mesh_raw):
    intended = plan["levels"][level]
    require(grid["status"]=="pass" and grid["configuration_sha256"]==intended["configuration_sha256"]
            and grid["period_s"]==plan["period_s"] and grid["phases"]==plan["phases"]
            and grid["macro_steps_per_phase"]==intended["nominal_macro_steps_per_phase"]
            and grid["nominal_dt_s"]==intended["nominal_dt_s"]
            and grid["native_substeps_per_macro"]==1 and grid["rejected_steps"]==0,
            "actual integration grid differs from registered strict plan: "+level)
    expected = {(v["domain"],v["vessel"]):v for v in intended["declared_mesh"]}
    actual = {(v["domain"],v["vessel"]):v for v in grid["mesh"]}
    require(len(actual)==len(grid["mesh"]) and set(actual)==set(expected),
            "actual mesh vessel identities differ from registered plan")
    for key,v in actual.items():
        p = expected[key]
        require(v["cells"]==p["cells"] and v["length_m"]==p["length_m"]
                and math.isclose(v["dx_m"],p["nominal_dx_m"],rel_tol=1e-14,abs_tol=0.),
                "actual mesh resolution differs from registered plan")
    require(sha256(mesh_raw)==grid["actual_mesh_sha256"],"canonical actual mesh hash mismatch")


def assemble(source, output):
    source = source.resolve(strict=True)
    output = output.absolute()
    require(not output.exists() and not output.is_symlink(),"qualification bundle must be new")
    require(not output.resolve().is_relative_to(source),"qualification bundle must be outside original archive")
    plan, plan_hash = load_plan(source)
    protocol(plan,source)  # fail before copying a potentially large archive
    stage = pathlib.Path(tempfile.mkdtemp(prefix=".qualification-",dir=output.parent))
    try:
        batch_hash = snapshot(source,stage,plan,plan_hash)
        reference, observations, channels = protocol(plan,stage)
        suite = {"schema":2,"case_id":plan["case_id"],"reference_doi":plan["reference_doi"],
                 "solver_revision":plan["source_revisions"]["coupling"],"source_revisions":plan["source_revisions"],
                 "period_s":plan["period_s"],"invariant_configuration":bound(stage/"fine-input.json",stage),
                 "reference":reference,"channels":channels,"runs":{}}
        receipts, meshes, dts = {}, {}, {}
        for level in LEVELS:
            run = stage/"runs"/level
            native = run/"native"
            cfg = stage/"configurations"/(level+".json")
            # Recompute, rather than accept an earlier pass receipt.
            periodic = periodic_audit(native,True)
            require(periodic["status"]=="pass" and periodic["converged"] is True,
                    "independent periodic conservation audit failed")
            write_report(run/"periodic_audit.json",periodic)
            grid = grid_audit(archive_file(cfg),{k:archive_file(native/k) for k in NAMES})
            mesh_raw = canonical(grid["mesh"])
            crosscheck_grid(plan,level,grid,mesh_raw)
            (run/"actual_mesh.json").write_bytes(mesh_raw)
            write_report(run/"grid_audit.json",grid)
            mapping = {"schema":1,"case_id":plan["case_id"],"observations":observations,
                       "inputs":{role:bound(native/name,run) for role,name in RAW_NAMES.items()}}
            (run/"mapping.json").write_bytes(canonical(mapping))
            data, receipt = export(run/"mapping.json")
            require(receipt["status"]=="pass" and receipt["period_s"]==plan["period_s"]
                    and receipt["phases"]==plan["phases"] and receipt["cycles"]==grid["cycles"],
                    "waveform and discretization receipts disagree")
            (run/"waveform.csv").write_bytes(data)
            write_report(run/"waveform_receipt.json",receipt)
            meshes[level],dts[level] = grid["actual_mesh_sha256"],grid["nominal_dt_s"]
            waveform_spec = dict(receipt["waveform"], **bound(run/"waveform.csv",stage))
            require(waveform_spec["sha256"]==receipt["waveform"]["sha256"],"waveform hash mismatch")
            suite["runs"][level] = dict(waveform_spec,mesh_scale=plan["levels"][level]["mesh_scale"],
                dt_s=dts[level],native_evidence={"effective_configuration":bound(cfg,stage),
                    "mesh":bound(run/"actual_mesh.json",stage),"execution_log":bound(run/"execution.log",stage),
                    "exit_code":0})
            receipts[level] = {k:digest_file(run/k) for k in (
                "periodic_audit.json","grid_audit.json","waveform_receipt.json","mapping.json","run_receipt.json")}
        require(len({meshes[k] for k in ("space_coarse","space_medium","fine")})==3
                and meshes["time_coarse"]==meshes["time_medium"]==meshes["fine"],
                "actual mesh hashes violate independent space/time sweeps")
        require(dts["space_coarse"]==dts["space_medium"]==dts["fine"],
                "actual spatial sweep changed the accepted time step")
        (stage/"suite.json").write_bytes(canonical(suite))
        report = refine_audit(stage/"suite.json",stage/"literature_audit.json")
        write_report(stage/"literature_audit.json",report)
        result = {"schema":1,"status":report["status"],"case_id":plan["case_id"],
                  "reference_doi":plan["reference_doi"],"plan_sha256":plan_hash,
                  "protocol_sha256":digest_file(stage/"protocol.json"),
                  "batch_receipt_sha256":batch_hash,"suite_sha256":digest_file(stage/"suite.json"),
                  "literature_audit_sha256":digest_file(stage/"literature_audit.json"),
                  "runs":receipts,"scope":"archived strict native-grid, periodic and waveform qualification; not authenticated execution or clinical validation"}
        write_report(stage/"qualification.json",result)
        require(not output.exists() and not output.is_symlink(),"qualification destination already exists")
        stage.rename(output)
        return result
    finally:
        if stage.exists():
            shutil.rmtree(stage)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command",required=True)
    p = sub.add_parser("preflight")
    p.add_argument("archive",type=pathlib.Path)
    a = sub.add_parser("assemble")
    a.add_argument("archive",type=pathlib.Path)
    a.add_argument("new_bundle",type=pathlib.Path)
    args = parser.parse_args()
    if args.command=="preflight":
        plan, plan_hash = load_plan(args.archive)
        protocol(plan,args.archive)
        result = {"status":"preflight-pass","plan_sha256":plan_hash,
                  "scope":"registered protocol/reference checks only; no native execution"}
    else:
        result = assemble(args.archive,args.new_bundle)
    print(json.dumps(result,indent=2,sort_keys=True,allow_nan=False))
    raise SystemExit(1 if result["status"]=="fail" else 0)


if __name__ == "__main__":
    main()
