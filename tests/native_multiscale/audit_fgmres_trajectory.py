#!/usr/bin/env python3
"""Audit scaled Newton true residuals through dense, LU and FieldSplit restarts."""
import csv
import hashlib
import json
import math
import sys
import unittest
from pathlib import Path

HEADER = ("step", "correction", "solver", "local_inverse", "rhs_norm", "true_residual",
          "relative_tol", "absolute_tol", "pc_applications", "matvecs", "linear_iterations")
RTOL, ATOL = 1e-10, 1e-13
SCHEDULE = (("dense", "none"), ("fgmres", "lu"), ("fgmres", "fieldsplit"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(row, key):
    value = float(row[key])
    require(math.isfinite(value) and value >= 0., f"invalid {key}")
    return value


def integer(row, key):
    value = number(row, key)
    require(value.is_integer(), f"noninteger {key}")
    return int(value)


def verify(windows, history):
    require(len(windows) == len(SCHEDULE), "expected three accepted windows")
    counts = {}
    max_ratio = 0.
    offset = 0
    for step, ((solver, inverse), window) in enumerate(zip(SCHEDULE, windows), 1):
        require(integer(window, "step") == step, "incorrect window order")
        n = integer(window, "newton_iterations")
        matvecs = integer(window, "matvecs")
        iterations = integer(window, "linear_iterations")
        require(n > 0 and matvecs > 0 and iterations > 0, "missing Newton work")
        require(offset+n <= len(history), "missing Newton corrections")
        pc_count = None
        for k, row in enumerate(history[offset:offset+n], 1):
            require(integer(row, "step") == step and integer(row, "correction") == k,
                    "noncontiguous correction ledger")
            require(row["solver"] == solver and row["local_inverse"] == inverse,
                    "wrong linear solver or local inverse for window")
            require(number(row, "relative_tol") == RTOL and number(row, "absolute_tol") == ATOL,
                    "unexpected linear tolerances")
            rhs = number(row, "rhs_norm")
            residual = number(row, "true_residual")
            limit = max(ATOL, RTOL*rhs)
            require(residual <= limit, "true linear residual above recomputed limit")
            max_ratio = max(max_ratio, residual/limit)
            pc = integer(row, "pc_applications")
            require((pc == 0 if solver == "dense" else pc > 0), "wrong PC execution receipt")
            require(pc_count is None or pc == pc_count, "inconsistent window PC count")
            pc_count = pc
            require(integer(row, "matvecs") == matvecs and
                    integer(row, "linear_iterations") == iterations, "linear work count mismatch")
        counts[str(step)] = {"solver": solver, "local_inverse": inverse,
                             "corrections": n, "pc_applications": pc_count,
                             "matvecs": matvecs, "linear_iterations": iterations}
        offset += n
    require(offset == len(history), "unexpected trailing correction rows")
    return {"status": "pass", "scope": "reported scaled true residual norms, dense/LU/FieldSplit continuation",
            "windows": counts, "max_true_residual_over_limit": max_ratio}


def audit(windows, linear):
    with windows.open(newline="", encoding="utf-8") as f:
        w = list(csv.DictReader(f))
    with linear.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        require(tuple(reader.fieldnames or ()) == HEADER, "unexpected linear receipt schema")
        h = list(reader)
    result = verify(w, h)
    result["sha256"] = {"windows": hashlib.sha256(windows.read_bytes()).hexdigest(),
                        "linear": hashlib.sha256(linear.read_bytes()).hexdigest()}
    return result


class Tests(unittest.TestCase):
    def fixture(self):
        w = [{"step": str(i), "newton_iterations": "2", "matvecs": "8",
              "linear_iterations": "2"} for i in (1, 2, 3)]
        h = [dict(zip(HEADER, (str(i), str(k), solver, inverse, "1e-2", "1e-13", "1e-10", "1e-13",
                              str(0 if i == 1 else 2), "8", "2")))
             for i, (solver, inverse) in enumerate(SCHEDULE, 1) for k in (1, 2)]
        return w, h

    def test_valid(self):
        report = verify(*self.fixture())
        self.assertEqual(report["status"], "pass")
        self.assertEqual(report["windows"]["3"]["local_inverse"], "fieldsplit")

    def test_wrong_local_inverse(self):
        for row, invalid in ((0, "lu"), (2, "fieldsplit"), (4, "lu")):
            w, h = self.fixture()
            h[row]["local_inverse"] = invalid
            with self.assertRaises(ValueError):
                verify(w, h)

    def test_corrupt_correction(self):
        for key, value in (("true_residual", "1e-8"), ("pc_applications", "0"),
                           ("solver", "dense"), ("correction", "3"), ("rhs_norm", "nan"),
                           ("relative_tol", "1e-2"), ("matvecs", "7")):
            with self.subTest(key=key):
                w, h = self.fixture()
                h[2][key] = value
                with self.assertRaises(ValueError):
                    verify(w, h)

    def test_missing_and_extra(self):
        w, h = self.fixture()
        for rows in (h[:-1], h+[h[-1]], h[1:], h[:4]):
            with self.assertRaises(ValueError):
                verify(w, rows)


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        unittest.main(argv=[sys.argv[0]])
    else:
        windows, linear, target = map(Path, sys.argv[1:])
        require(target.resolve() not in (windows.resolve(), linear.resolve()), "cannot overwrite raw evidence")
        report = audit(windows, linear)
        target.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        print(json.dumps(report, allow_nan=False))
