#!/usr/bin/env python3
"""Independent audit of external-candidate vs native-solved fixed-port BE receipts."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile
import unittest

COLUMNS = ("source", "step", "tag", "t0_s", "t1_s", "dt_s", "pressure_pa",
           "area_m2", "outward_q_m3_s", "outward_volume_m3", "outward_work_j",
           "volume_before_m3", "volume_after_m3", "returned_inward_m3")
SOURCES = ("native", "external")
TAGS = (1, 7)
# Existing synthetic fixed-port BE inventory budget; not a clinical tolerance.
MASS_ABS, MASS_REL = 5e-7, 0.03


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-14)


def audit(path):
    records = {}
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        require(tuple(reader.fieldnames or ()) == COLUMNS, "invalid ledger header")
        for row in reader:
            require(None not in row and all(v is not None for v in row.values()), "malformed row")
            source, step, tag = row["source"], int(row["step"]), int(row["tag"])
            key = source, step, tag
            require(source in SOURCES and step in (1, 2) and tag in TAGS and key not in records,
                    "unexpected or duplicate accepted receipt")
            data = {k: float(row[k]) for k in COLUMNS[3:]}
            require(all(map(math.isfinite, data.values())), "nonfinite accepted receipt")
            records[key] = data
    require(set(records) == {(s, k, t) for s in SOURCES for k in (1, 2) for t in TAGS},
            "incomplete accepted ledger")
    maxima = {"mass_defect_m3": 0.0, "transport_defect_m3": 0.0, "work_defect_j": 0.0}
    parity = {k: 0.0 for k in COLUMNS[3:]}
    for source in SOURCES:
        last, previous, activity = 0.0, None, 0.0
        for step, dt in enumerate((0.004, 0.003), 1):
            a, b = [records[source, step, tag] for tag in TAGS]
            for tag, r in zip(TAGS, (a, b)):
                require(r["t0_s"] == last and r["dt_s"] == dt and r["t1_s"] == last + dt,
                        "accepted clock or step length mismatch")
                expected_p = (0.2 + 0.02 * (step - 1)) if tag == 1 else (0.1 - 0.01 * (step - 1))
                require(close(r["pressure_pa"], expected_p) and close(r["area_m2"], 0.5),
                        "fixed-port command or area mismatch")
                require(r["volume_before_m3"] > 0 and r["volume_after_m3"] > 0,
                        "nonpositive fluid inventory")
                qdt = dt * r["outward_q_m3_s"]
                work = r["pressure_pa"] * r["outward_volume_m3"]
                require(close(qdt, r["outward_volume_m3"]) and
                        close(r["returned_inward_m3"], -r["outward_volume_m3"]), "BE signed transport mismatch")
                require(close(work, r["outward_work_j"]), "BE pressure work mismatch")
                maxima["transport_defect_m3"] = max(maxima["transport_defect_m3"], abs(qdt-r["outward_volume_m3"]))
                maxima["work_defect_j"] = max(maxima["work_defect_j"], abs(work-r["outward_work_j"]))
                activity += abs(r["outward_volume_m3"])
            before, after = a["volume_before_m3"], a["volume_after_m3"]
            require(before == b["volume_before_m3"] and after == b["volume_after_m3"], "port inventory disagreement")
            require(previous is None or before == previous, "restart inventory discontinuity")
            inward = math.fsum(r["returned_inward_m3"] for r in (a, b))
            defect = abs(math.fsum((after, -before, -inward)))
            require(defect <= MASS_ABS + MASS_REL * abs(inward), "fluid inventory balance exceeded")
            maxima["mass_defect_m3"] = max(maxima["mass_defect_m3"], defect)
            last, previous = a["t1_s"], after
        require(activity > 1e-9, "trivial port activity")
    for step in (1, 2):
        for tag in TAGS:
            a, b = records["native", step, tag], records["external", step, tag]
            for k in COLUMNS[3:]:
                require(close(a[k], b[k]), f"external/native parity failed: {step}/{tag}/{k}")
                parity[k] = max(parity[k], abs(a[k] - b[k]))
    return {"status": "pass", "scope": "two-window single-rank fixed-port held-pressure BE ledger; not full energy or kinematic audit",
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "rows": len(records),
            "maxima": maxima, "max_native_external_difference": parity,
            "inventory_budget": {"absolute_m3": MASS_ABS, "relative": MASS_REL}}


class AuditTests(unittest.TestCase):
    def fixture(self):
        rows = []
        for source in SOURCES:
            t, before = 0.0, 1.0
            for step, dt in enumerate((0.004, 0.003), 1):
                q = (0.02, -0.03)
                after = before - dt * sum(q)
                for tag, rate, p in zip(TAGS, q, (0.2 + 0.02*(step-1), 0.1-0.01*(step-1))):
                    v = dt * rate
                    rows.append(dict(zip(COLUMNS, (source, step, tag, t, t+dt, dt, p, 0.5,
                                                   rate, v, p*v, before, after, -v))))
                t, before = t+dt, after
        return rows

    def check_rows(self, rows):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "raw.csv"
            with path.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.DictWriter(stream, fieldnames=COLUMNS)
                writer.writeheader()
                writer.writerows(rows)
            return audit(path)

    def test_valid(self):
        self.assertEqual(self.check_rows(self.fixture())["status"], "pass")

    def test_corruption(self):
        for key, value in (("outward_work_j", 10.0), ("returned_inward_m3", 0.0),
                           ("t1_s", 0.005), ("volume_after_m3", 2.0), ("area_m2", float("nan"))):
            with self.subTest(key=key):
                rows = self.fixture()
                rows[0][key] = value
                with self.assertRaises(ValueError):
                    self.check_rows(rows)
        # Corrupt both ports together: inventory disagreement alone must not be the gate.
        rows = self.fixture()
        for row in rows[:2]:
            row["volume_after_m3"] += 0.001
        with self.assertRaisesRegex(ValueError, "inventory balance"):
            self.check_rows(rows)

    def test_duplicate_and_missing(self):
        rows = self.fixture()
        for bad in (rows + [rows[0]], rows[:-1]):
            with self.assertRaises(ValueError):
                self.check_rows(bad)

    def test_continuity_and_parity(self):
        rows = self.fixture()
        for row in rows[2:4]:
            row["volume_before_m3"] += 0.001
            row["volume_after_m3"] += 0.001
        with self.assertRaisesRegex(ValueError, "restart inventory"):
            self.check_rows(rows)
        rows = self.fixture()
        # Change external rates in opposite directions: preserve net volume and work identities.
        for row, delta in zip(rows[4:6], (0.001, -0.001)):
            row["outward_q_m3_s"] += delta
            row["outward_volume_m3"] = row["dt_s"] * row["outward_q_m3_s"]
            row["returned_inward_m3"] = -row["outward_volume_m3"]
            row["outward_work_j"] = row["pressure_pa"] * row["outward_volume_m3"]
        with self.assertRaisesRegex(ValueError, "parity failed"):
            self.check_rows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    require(args.raw.resolve() != args.report.resolve(), "report must not overwrite raw receipt")
    result = audit(args.raw)
    args.report.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    import sys
    if sys.argv[1:] == ["--self-test"]:
        unittest.main(argv=[sys.argv[0]])
    else:
        main()
