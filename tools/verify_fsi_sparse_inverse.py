#!/usr/bin/env python3
"""Independently reconstruct both sparse FSI inverse residuals from raw coefficients."""
import csv
import hashlib
import json
import math
import sys
import unittest
from pathlib import Path

FIELDS = ("velocity", "pressure", "mesh", "structure")
HEADERS = {
    "external_sparse_rows.csv": ("accepted_step", "row", "field", "b1", "b7"),
    "external_sparse_matrix.csv": ("accepted_step", "row", "column", "value"),
    "external_sparse_vectors.csv": ("accepted_step", "rhs", "row", "b", "dense", "lu", "fieldsplit"),
    "external_sparse_inverse.csv": ("accepted_step", "rhs", "unknowns", "nnz", "rhs_norm", "true_residual", "limit", "dense_error", "dense_norm"),
    "external_fieldsplit_inverse.csv": ("accepted_step", "rhs", "velocity_rows", "pressure_rows", "mesh_rows", "structure_rows", "nnz", "rhs_norm", "true_residual", "limit", "dense_error", "dense_norm"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def finite(value):
    value = float(value)
    require(math.isfinite(value), "nonfinite sparse inverse evidence")
    return value


def index(value):
    n = int(value)
    require(n >= 0, "negative evidence index")
    return n


def load(path, header):
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        require(tuple(reader.fieldnames or ()) == header, "invalid header: " + path.name)
        rows = list(reader)
    require(rows and all(None not in r and None not in r.values() for r in rows),
            "empty or malformed evidence: " + path.name)
    return rows


def keyed(rows, keys):
    out = {}
    for row in rows:
        key = tuple(index(row[k]) for k in keys)
        require(key not in out, "duplicate evidence key")
        out[key] = row
    return out


def norm(x):
    return math.hypot(*x)


def close(a, b, label, atol=1e-12, rtol=1e-9):
    require(math.isfinite(a) and math.isfinite(b) and math.isclose(a, b, rel_tol=rtol, abs_tol=atol), label)


def verify(tables):
    require(set(tables) == set(HEADERS), "incomplete sparse evidence")
    rows, entries, vectors, lu, split = [keyed(tables[name], keys) for name, keys in (
        ("external_sparse_rows.csv", ("accepted_step", "row")),
        ("external_sparse_matrix.csv", ("accepted_step", "row", "column")),
        ("external_sparse_vectors.csv", ("accepted_step", "rhs", "row")),
        ("external_sparse_inverse.csv", ("accepted_step", "rhs")),
        ("external_fieldsplit_inverse.csv", ("accepted_step", "rhs")),
    )]
    require(set(lu) == set(split) == {(s, k) for s in (0, 1) for k in range(4)},
            "expected four RHS for each of two native states")
    require(all(key[0] in (0, 1) for table in (rows, entries, vectors) for key in table),
            "unexpected native state")
    report = []
    previous_fields = None
    for step in (0, 1):
        ids = sorted(i for s, i in rows if s == step)
        n = len(ids)
        require(0 < n <= 2048 and ids == list(range(n)), "incomplete independent row numbering")
        kinds = [rows[step, i]["field"] for i in ids]
        require(set(kinds) == set(FIELDS), "invalid or empty physical field")
        require(previous_fields is None or kinds == previous_fields, "restarted field partition changed")
        previous_fields = kinds
        a = [[] for _ in ids]
        for (s, i, j), entry in entries.items():
            if s != step:
                continue
            require(i < n and j < n, "CSR entry outside row layout")
            value = finite(entry["value"])
            require(value != 0., "explicit zero in canonical CSR")
            a[i].append((j, value))
        for row in a:
            row.sort()
        nnz = sum(map(len, a))
        require(0 < nnz < n*n and all(a), "empty row or nonsparse reference matrix")
        require({(k, i) for s, k, i in vectors if s == step} == {(k, i) for k in range(4) for i in ids},
                "missing or unexpected raw inverse vector entries")
        direction = [math.sin(.37*(i+1)) for i in ids]
        for k in range(4):
            b, xd, xl, xs = [[finite(vectors[step, k, i][key]) for i in ids]
                              for key in ("b", "dense", "lu", "fieldsplit")]
            expected = ([math.fsum(v*direction[j] for j, v in row) for row in a] if k == 0 else
                        [finite(rows[step, i]["b1" if k == 1 else "b7"]) for i in ids] if k < 3 else [0.]*n)
            for i in ids:
                close(b[i], expected[i], "RHS does not match native direction/port/zero command")
            bn, dn = norm(b), norm(xd)
            limit = 1e-12 + 1e-9*bn
            dense_r = norm([math.fsum(v*xd[j] for j, v in row)-b[i] for i, row in enumerate(a)])
            require(dense_r <= limit, "dense reference fails independent CSR residual")
            for name, x, r, atol, rtol in (("lu", xl, lu[step, k], 1e-8, 1e-7),
                                         ("fieldsplit", xs, split[step, k], 1e-7, 1e-6)):
                require(index(r["nnz"]) == nnz, "reported sparse count mismatch")
                if name == "lu":
                    require(index(r["unknowns"]) == n, "reported unknown count mismatch")
                else:
                    require(all(index(r[f+"_rows"]) == kinds.count(f) for f in FIELDS), "reported field count mismatch")
                defect = norm([math.fsum(v*x[j] for j, v in row)-b[i] for i, row in enumerate(a)])
                error = norm([u-v for u, v in zip(x, xd)])
                require(defect <= limit and error <= atol+rtol*dn, "independent sparse inverse acceptance failed")
                close(finite(r["rhs_norm"]), bn, "RHS norm mismatch")
                close(finite(r["dense_norm"]), dn, "dense norm mismatch")
                close(finite(r["limit"]), limit, "residual limit mismatch", atol=1e-18)
                close(finite(r["true_residual"]), defect, "true residual receipt mismatch")
                close(finite(r["dense_error"]), error, "dense correction error mismatch")
                if k == 3:
                    require(bn == 0. and dn == 0. and norm(x) == 0., "nonzero solution to zero RHS")
                report.append(dict(accepted_step=step, rhs=k, solver=name, residual=defect, limit=limit, dense_error=error))
    return {"status": "pass", "scope": "bounded serial sparse inverse raw matrix/vector reconstruction", "cases": report}


def audit(root):
    out = verify({name: load(root/name, header) for name, header in HEADERS.items()})
    out["sha256"] = {name: hashlib.sha256((root/name).read_bytes()).hexdigest() for name in HEADERS}
    return out


class Tests(unittest.TestCase):
    def fixture(self):
        t = {name: [] for name in HEADERS}
        def row(name, *values):
            t[name].append(dict(zip(HEADERS[name], map(str, values))))
        for s in (0, 1):
            for i, field in enumerate(FIELDS):
                row("external_sparse_rows.csv", s, i, field, float(i == 0), float(i == 1))
                row("external_sparse_matrix.csv", s, i, i, 2.)
            for k in range(4):
                b = ([2*math.sin(.37*(i+1)) for i in range(4)] if k == 0 else
                     [float(i == k-1) for i in range(4)] if k < 3 else [0.]*4)
                x = [v/2 for v in b]
                for i in range(4):
                    row("external_sparse_vectors.csv", s, k, i, b[i], x[i], x[i], x[i])
                tail = (4, norm(b), 0., 1e-12+1e-9*norm(b), 0., norm(x))
                row("external_sparse_inverse.csv", s, k, 4, *tail)
                row("external_fieldsplit_inverse.csv", s, k, 1, 1, 1, 1, *tail)
        return t

    def test_valid(self):
        self.assertEqual(len(verify(self.fixture())["cases"]), 16)

    def test_corruption(self):
        for name, key, value in (("external_sparse_matrix.csv", "value", "3"),
                                 ("external_sparse_rows.csv", "field", "mesh"),
                                 ("external_sparse_vectors.csv", "lu", "99"),
                                 ("external_sparse_vectors.csv", "fieldsplit", "nan"),
                                 ("external_sparse_inverse.csv", "limit", "1"),
                                 ("external_fieldsplit_inverse.csv", "pressure_rows", "2")):
            with self.subTest(name=name, key=key):
                t = self.fixture()
                t[name][0][key] = value
                with self.assertRaises(ValueError):
                    verify(t)

    def test_missing_duplicate(self):
        for name in HEADERS:
            for duplicate in (False, True):
                with self.subTest(name=name, duplicate=duplicate):
                    t = self.fixture()
                    if duplicate:
                        t[name].append(t[name][0])
                    else:
                        t[name].pop()
                    with self.assertRaises(ValueError):
                        verify(t)


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        unittest.main(argv=[sys.argv[0]])
    else:
        root, target = map(Path, sys.argv[1:])
        require(target.resolve() not in {(root/name).resolve() for name in HEADERS}, "cannot overwrite raw evidence")
        result = audit(root)
        target.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        print(json.dumps(result, allow_nan=False))
