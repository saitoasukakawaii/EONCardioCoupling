#!/usr/bin/env python3
"""Fail-closed MONO release evidence inventory. Not a scientific verifier itself."""
import argparse
import hashlib
import json
import pathlib
import re
import subprocess
import sys

IDS = ["MONO-%02d" % n for n in range(10, 19)]
SHA = re.compile(r"[0-9a-f]{40}")
HASH = re.compile(r"[0-9a-f]{64}")
STATES = {"implemented", "partial", "in_review", "not_implemented"}

def unique_object(pairs):
    obj = {}
    for k, v in pairs:
        if k in obj:
            raise ValueError("duplicate JSON key: " + k)
        obj[k] = v
    return obj

def load(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream, object_pairs_hook=unique_object)

def safe_path(root, name):
    if not isinstance(name, str) or not name:
        raise ValueError("invalid evidence path")
    rel = pathlib.Path(name)
    if rel.is_absolute() or ".." in rel.parts:
        raise ValueError("evidence path must be relative and inside root")
    path = (root / rel).resolve()
    path.relative_to(root)
    if not path.is_file():
        raise ValueError("missing evidence file: " + name)
    return path

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()

def evaluate(registry, root, commit):
    if not isinstance(commit, str) or SHA.fullmatch(commit) is None:
        raise ValueError("candidate must be a full lowercase Git commit SHA")
    root = pathlib.Path(root).resolve()
    req = registry.get("requirements")
    if registry.get("schema_version") != 1 or not isinstance(req, list):
        raise ValueError("unsupported release registry")
    if [r.get("id") for r in req] != IDS:
        raise ValueError("registry must enumerate MONO-10 through MONO-18 exactly once")
    audits = set()
    rows = []
    for r in req:
        state, name = r.get("implementation"), r.get("audit")
        if state not in STATES or not isinstance(name, str) or name in audits:
            raise ValueError("invalid or duplicate requirement audit")
        audits.add(name)
        if state != "implemented" and not r.get("blocker"):
            raise ValueError("unimplemented requirement has no blocker")
        problems = []
        if state != "implemented":
            problems.append("implementation: " + r["blocker"])
        try:
            path = safe_path(root, name)
            data = load(path)
            if (data.get("schema_version") != 1 or data.get("case_id") != r["id"] or
                data.get("source_commit") != commit or data.get("status") != "pass"):
                raise ValueError("audit identity, candidate commit or result mismatch")
            artifacts = data.get("raw_artifacts")
            if not isinstance(artifacts, list) or not artifacts:
                raise ValueError("no raw evidence artifacts")
            seen = set()
            for artifact in artifacts:
                raw = safe_path(root, artifact.get("path"))
                sha = artifact.get("sha256")
                if raw == path or raw in seen or not isinstance(sha, str) or HASH.fullmatch(sha) is None:
                    raise ValueError("invalid, self-referential or duplicate raw artifact")
                seen.add(raw)
                if digest(raw) != sha:
                    raise ValueError("raw artifact hash mismatch: " + artifact["path"])
        except (OSError, ValueError, TypeError, AttributeError) as error:
            problems.append("evidence: " + str(error))
        rows.append({"id": r["id"], "implementation": state, "accepted": not problems,
                     "problems": problems})
    return {"schema_version": 1, "candidate_commit": commit,
            "scope": registry.get("scope", ""),
            "status": "pass" if all(r["accepted"] for r in rows) else "blocked",
            "requirements": rows}

def git(root, *args):
    return subprocess.check_output(["git", "-C", str(root), *args], text=True).strip()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("evidence", type=pathlib.Path, help="directory of independent standardized audits and raw data")
    parser.add_argument("--registry", type=pathlib.Path,
        default=pathlib.Path(__file__).resolve().parents[1] / "validation" / "mono_release_gate.json")
    parser.add_argument("--report", type=pathlib.Path)
    args = parser.parse_args()
    root = pathlib.Path(__file__).resolve().parents[1]
    try:
        commit = git(root, "rev-parse", "HEAD")
        if git(root, "status", "--porcelain", "--untracked-files=no"):
            raise ValueError("tracked candidate worktree is dirty")
        result = evaluate(load(args.registry), args.evidence, commit)
    except (OSError, subprocess.CalledProcessError, ValueError, TypeError, AttributeError) as error:
        result = {"status": "blocked", "error": str(error)}
    output = json.dumps(result, indent=2, ensure_ascii=False) + "\n"
    if args.report:
        args.report.write_text(output, encoding="utf-8")
    print(output, end="")
    return 0 if result["status"] == "pass" else 1

if __name__ == "__main__":
    sys.exit(main())
