#!/usr/bin/env python3
"""Audit sparse inverse work counters and storage payload, not performance speedup."""
import csv
import hashlib
import json
import math
import sys
import unittest
from pathlib import Path

PROFILE = "external_sparse_profile.csv"
SUMMARIES = {"lu": "external_sparse_inverse.csv", "fieldsplit": "external_fieldsplit_inverse.csv"}
HEADER = ("accepted_step", "solver", "call", "rhs", "replay", "unknowns", "nnz",
          "index_bytes", "value_bytes", "csr_payload_bytes", "dense_payload_bytes",
          "setups", "solves", "last_iterations", "total_iterations", "setup_seconds",
          "solve_seconds", "true_residual")
SCHEDULE = {"lu": ((0, 0), (0, 1), (1, 0), (2, 0), (3, 0)),
            "fieldsplit": tuple((k, 0) for k in range(4))}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def integer(r, key):
    x = int(r[key])
    require(x >= 0, "negative counter: " + key)
    return x


def number(r, key):
    x = float(r[key])
    require(math.isfinite(x) and x >= 0., "invalid measurement: " + key)
    return x


def verify(profile, summaries):
    require(set(summaries) == set(SUMMARIES), "missing solver summaries")
    expected = {(s, k) for s in (0, 1) for k in range(4)}
    keyed = {}
    for solver, summary in summaries.items():
        table = {}
        for r in summary:
            key = (integer(r, "accepted_step"), integer(r, "rhs"))
            require(key not in table, "duplicate summary key")
            table[key] = r
        require(set(table) == expected, "incomplete solver summary")
        keyed[solver] = table
    groups = {(s, solver): [] for s in (0, 1) for solver in SUMMARIES}
    for r in profile:
        key = (integer(r, "accepted_step"), r["solver"])
        require(key in groups, "unexpected profile solver or state")
        groups[key].append(r)
    result = []
    for (step, solver), rows in groups.items():
        schedule = SCHEDULE[solver]
        require(len(rows) == len(schedule), "unexpected number of RHS calls")
        setup_time = None
        previous_solve, previous_iterations = 0., 0
        dimensions = None
        for call, (r, (rhs, replay)) in enumerate(zip(rows, schedule), 1):
            require(integer(r, "call") == integer(r, "solves") == call and
                    integer(r, "rhs") == rhs and integer(r, "replay") == replay and
                    integer(r, "setups") == 1, "setup reuse or call order mismatch")
            s = keyed[solver][step, rhs]
            n, nnz = integer(r, "unknowns"), integer(r, "nnz")
            sn = integer(s, "unknowns") if solver == "lu" else sum(
                integer(s, f + "_rows") for f in ("velocity", "pressure", "mesh", "structure"))
            require(0 < n <= 2048 and n == sn and 0 < nnz < n*n and
                    nnz == integer(s, "nnz"), "matrix dimensions mismatch")
            ib, vb = integer(r, "index_bytes"), integer(r, "value_bytes")
            require(ib in (4, 8) and vb == 8, "unexpected scalar/index widths")
            csr, dense = integer(r, "csr_payload_bytes"), integer(r, "dense_payload_bytes")
            require(csr == (n+1+nnz)*ib+nnz*vb and dense == n*n*vb, "payload byte count mismatch")
            current = (n, nnz, ib, vb, csr, dense)
            require(dimensions is None or current == dimensions, "frozen matrix changed within receipt")
            dimensions = current
            setup, solve = number(r, "setup_seconds"), number(r, "solve_seconds")
            require((setup_time is None or setup == setup_time) and solve >= previous_solve,
                    "setup duration changed or solve time decreased")
            it, total = integer(r, "last_iterations"), integer(r, "total_iterations")
            require(total == previous_iterations + it, "iteration accumulation mismatch")
            bn, residual = number(s, "rhs_norm"), number(r, "true_residual")
            require(residual <= 1e-12 + 1e-9*bn, "profile residual exceeds acceptance limit")
            if not replay:
                require(math.isclose(residual, number(s, "true_residual"), rel_tol=1e-9, abs_tol=1e-12),
                        "profile and inverse residual disagree")
            if solver == "fieldsplit" and bn > 1e-14:
                require(it > 0, "no iterations for nontrivial FieldSplit RHS")
            setup_time, previous_solve, previous_iterations = setup, solve, total
        n, nnz, ib, vb, csr, dense = dimensions
        result.append(dict(accepted_step=step, solver=solver, unknowns=n, nnz=nnz,
                           successful_setups=1, successful_solves=len(rows), total_iterations=previous_iterations,
                           setup_seconds=setup_time, cumulative_solve_seconds=previous_solve,
                           csr_payload_bytes=csr, dense_payload_bytes=dense, payload_ratio=csr/dense))
    return {"status": "pass", "scope": "observed successful work and matrix payload only", "receipts": result}


def read(path, header=None):
    with path.open(newline="", encoding="utf-8") as f:
        r = csv.DictReader(f)
        if header is not None:
            require(tuple(r.fieldnames or ()) == header, "unexpected profile schema")
        rows = list(r)
    require(rows and all(None not in r and None not in r.values() for r in rows), "invalid CSV rows")
    return rows


def audit(root):
    result = verify(read(root/PROFILE, HEADER), {k: read(root/v) for k, v in SUMMARIES.items()})
    result["sha256"] = {n: hashlib.sha256((root/n).read_bytes()).hexdigest()
                        for n in (PROFILE, *SUMMARIES.values())}
    return result


class Tests(unittest.TestCase):
    def fixture(self):
        rows, summaries = [], {s: [] for s in SUMMARIES}
        for step in (0, 1):
            for solver, schedule in SCHEDULE.items():
                for k in range(4):
                    s = dict(accepted_step=step, rhs=k, nnz=4, rhs_norm=int(k != 3), true_residual=0)
                    s.update(unknowns=4) if solver == "lu" else s.update(
                        velocity_rows=1, pressure_rows=1, mesh_rows=1, structure_rows=1)
                    summaries[solver].append(s)
                for i, (k, replay) in enumerate(schedule, 1):
                    rows.append(dict(zip(HEADER, (step, solver, i, k, replay, 4, 4, 8, 8, 104, 128,
                                                  1, i, 1, i, .02, .001*i, 0.))))
        return rows, summaries

    def test_valid(self):
        self.assertEqual(len(verify(*self.fixture())["receipts"]), 4)

    def test_corruption(self):
        for key, value in (("setups", 2), ("solves", 9), ("replay", 0), ("nnz", 8),
                           ("csr_payload_bytes", 1), ("setup_seconds", .03),
                           ("solve_seconds", 0.), ("total_iterations", 100), ("true_residual", 1.)):
            with self.subTest(key=key):
                rows, s = self.fixture()
                rows[1][key] = value
                with self.assertRaises(ValueError):
                    verify(rows, s)

    def test_missing_extra(self):
        rows, s = self.fixture()
        for changed in (rows[:-1], rows+[rows[-1]]):
            with self.assertRaises(ValueError):
                verify(changed, s)


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        unittest.main(argv=[sys.argv[0]])
    else:
        root, target = map(Path, sys.argv[1:])
        require(target.resolve() not in {(root/n).resolve() for n in (PROFILE, *SUMMARIES.values())},
                "cannot overwrite raw profile evidence")
        report = audit(root)
        target.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        print(json.dumps(report, allow_nan=False))
