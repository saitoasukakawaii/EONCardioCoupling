#!/usr/bin/env python3
"""Independent phase-history audit for the pinned synthetic full-field native orbit."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

from verify_native_biventricular_full_field import HEART, BED, BED_EP, heart_elastance

T, PHASES, DX, PA, ML = .8, 40, .025, 133.322387415, 1e-6
P = ["p_aorta", "p_distal_artery", "p_proximal_vein", "p_venous_return"]
Q = ["q_h_Ain", "q_h_Vout", "q_artery_in", "q_artery_out", "q_vein_in",
     "q_vein_out", "q_b_Aout", "q_b_Vin"]
STATE, ABS = [], []
for prefix, n, m in (("h", 8, 7), ("b", 4, 3)):
    for field, count, tol in (("p", n, .01), ("v", n, .005), ("q", m, .01)):
        STATE.extend(f"{prefix}_{field}_{i}" for i in range(count))
        ABS.extend([tol]*count)
for vessel in ("artery", "vein"):
    for field in ("a", "q"):
        STATE.extend(f"{vessel}_{field}_{i}" for i in range(4))
        ABS.extend([1e-9]*4)
STATE.extend(("native_volume", "heart_external", "bed_external"))
ABS.extend((1e-9, 1e-15, 1e-15))
CHANNELS = P+Q+STATE
TOL = [1.]*4+[1e-9]*8+ABS
HEADER = ["beat", "phase", "t0", "t1"]+CHANNELS
LIMITS = {"junction_flow_m3_s": 1e-10, "domain_bin_mass_m3": 2e-12,
          "native_inventory_m3": 2e-15, "inventory_drift_m3": 1e-9,
          "external_supply_m3": 1e-15, "pressure_law_mmhg": 1e-8,
          "branch_flow_ml_s": 1e-7, "port_pressure_mmhg": 1e-8}


def compare(a, b):
    if len(a) != PHASES or len(b) != PHASES:
        raise ValueError("incomplete beat comparison")
    worst = (0., 0, "")
    for j, (x, y) in enumerate(zip(a, b), 1):
        for name, tol in zip(CHANNELS, TOL):
            u, v = x[name], y[name]
            e = abs(u-v)/(tol+1e-3*max(abs(u), abs(v)))
            if not math.isfinite(e):
                raise ValueError("nonfinite periodic error")
            if e > worst[0]:
                worst = (e, j, name)
    return worst


def read_history(data, origin, cycles):
    if type(cycles) is not int or not 1 <= cycles <= 20 or not math.isfinite(origin):
        raise ValueError("invalid full-field history controls")
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames != HEADER:
        raise ValueError("invalid periodic history schema")
    rows = list(reader)
    if len(rows) != 1+cycles*PHASES:
        raise ValueError("missing or duplicate phase sample")
    result = []
    prev = origin
    for i, row in enumerate(rows):
        if None in row or any(x is None for x in row.values()):
            raise ValueError("ragged periodic row")
        k, j = (0, 0) if i == 0 else ((i-1)//PHASES+1, (i-1)%PHASES+1)
        if (row["beat"], row["phase"]) != (str(k), str(j)):
            raise ValueError("unordered phase history")
        x = {name: float(row[name]) for name in HEADER[2:]}
        if not all(math.isfinite(v) for v in x.values()):
            raise ValueError("nonfinite periodic row")
        end = origin if not i else origin+T*(float(k-1)+float(j)/PHASES)
        if x["t0"] != prev or x["t1"] != end or (i and end <= prev):
            raise ValueError("phase clock mismatch")
        if not i and any(x[n] != 0. for n in Q):
            raise ValueError("initial row must not contain interval flow")
        result.append(x)
        prev = end
    return result[0], [result[1+k*PHASES:1+(k+1)*PHASES] for k in range(cycles)]


def audit_physics(initial, beats, original_inventory, maxima):
    def measure(key, value):
        if not math.isfinite(value):
            raise ValueError("nonfinite physical residual")
        maxima[key] = max(maxima[key], abs(value))

    def vec(x, name, n):
        return [x[f"{name}_{i}"] for i in range(n)]

    def storage(x):
        h, b = vec(x, "h_v", 8), vec(x, "b_v", 4)
        a = vec(x, "artery_a", 4)+vec(x, "vein_a", 4)
        if min(h+b) < 0. or min(a) <= 0.:
            raise ValueError("invalid volume or area")
        return ML*math.fsum(h), DX*math.fsum(a), ML*math.fsum(b)

    previous = None
    for x in [initial]+[r for beat in beats for r in beat]:
        volumes = storage(x)
        measure("native_inventory_m3", volumes[1]-x["native_volume"])
        measure("inventory_drift_m3", math.fsum(volumes)-original_inventory)
        measure("external_supply_m3", x["heart_external"])
        measure("external_supply_m3", x["bed_external"])
        for name, E, edges, ports, junc in (
                ("h", heart_elastance(x["t1"]), HEART, (6, 7), (0, 3)),
                ("b", BED_EP, BED, (0, 3), (1, 2))):
            p, v, q = vec(x, name+"_p", len(E)), vec(x, name+"_v", len(E)), vec(x, name+"_q", len(edges))
            for i, e in enumerate(E):
                if e > 0.:
                    measure("pressure_law_mmhg", p[i]-e*(v[i]-20.))
                elif v[i] != 0.:
                    raise ValueError("pressure reservoir contains storage")
            for f, (i, j, R, diode) in zip(q, edges):
                dp = p[i]-p[j]
                if diode and (f < 0. or (dp <= 0. and f != 0.)):
                    raise ValueError("ideal valve law violated")
                measure("branch_flow_ml_s", f-(max(0., dp/R) if diode else dp/R))
            for i, j in zip(ports, junc):
                measure("port_pressure_mmhg", p[i]-x[P[j]]/PA)
        if previous is not None:
            dt = x["t1"]-x["t0"]
            q = [x[n] for n in Q]
            for i, j in ((0, 2), (3, 6), (7, 4), (5, 1)):
                measure("junction_flow_m3_s", q[i]+q[j])
            exchange = [math.fsum(q[:2])*dt, math.fsum(q[2:6])*dt, math.fsum(q[6:])*dt]
            for v0, v1, ex in zip(previous, volumes, exchange):
                measure("domain_bin_mass_m3", v1-v0-ex)
        previous = volumes
    for beat in beats[-2:]:
        for name in ("q_artery_in", "q_vein_out"):
            sign = 1. if name == "q_artery_in" else -1.
            if sign*math.fsum(r[name]*(r["t1"]-r["t0"]) for r in beat) <= 0.:
                raise ValueError("nonpositive net transport on final beats")


def audit(files):
    meta = json.loads(files["metadata.json"])
    if type(meta["schema"]) is not int or meta["schema"] != 1 or meta["exact_next_beat_replay"] is not True:
        raise ValueError("missing exact replay receipt")
    cycles, prep, origin = meta["cycles"], meta["prep_cycles"], meta["origin_s"]
    if (type(cycles) is not int or not 3 <= cycles <= 20 or type(prep) is not int or not 3 <= prep <= 100
            or origin != T*prep or not 0. <= meta["prep_worst_scaled_error"] <= 1.):
        raise ValueError("invalid preparation or full-field cycle budget")
    for key in ("accepted_steps", "rejected_steps", "direct_steps", "replay_steps", "stable_cycles"):
        if type(meta[key]) is not int or meta[key] < 0:
            raise ValueError("invalid execution counter")
    if (meta["accepted_steps"] < cycles*PHASES or meta["direct_steps"] < PHASES
            or meta["direct_steps"] != meta["replay_steps"]):
        raise ValueError("incomplete execution receipt")
    initial, beats = read_history(files["history.csv"], origin, cycles)
    direct_initial, direct = read_history(files["direct.csv"], beats[-1][-1]["t1"], 1)
    read_history(files["replay.csv"], beats[-1][-1]["t1"], 1)
    for a, b in (("direct.csv", "replay.csv"), ("converged.chk", "restored.chk"),
                 ("direct.chk", "replay.chk")):
        if not files[a] or files[a] != files[b]:
            raise ValueError("nonexact restored next-beat evidence")
    if any(direct_initial[name] != beats[-1][-1][name] for name in P+STATE):
        raise ValueError("restart predecessor not bound to converged beat")
    if files["direct.chk"] == files["converged.chk"]:
        raise ValueError("checkpoint did not advance")
    for name, end in (("converged.chk", beats[-1][-1]["t1"]), ("direct.chk", direct[-1][-1]["t1"])):
        fields = files[name].splitlines()[0].decode("utf-8").split()
        if len(fields) != 5 or fields[:2] != ["EONFULLFIELD", "1"] or float(fields[2]) != end or fields[3:] != ["4", "3"]:
            raise ValueError("checkpoint clock or topology mismatch")
    history, stable = [], 0
    for k in range(1, cycles):
        worst = compare(beats[k], beats[k-1])
        history.append({"cycle": k+1, "scaled_error": worst[0], "phase": worst[1], "channel": worst[2]})
        stable = stable+1 if worst[0] <= 1. else 0
        if stable >= 2 and k+1 != cycles:
            raise ValueError("driver continued beyond first convergence")
    if (stable < 2 or stable != meta["stable_cycles"] or
            not math.isclose(history[-1]["scaled_error"], meta["reported_error"], rel_tol=1e-10, abs_tol=1e-12)):
        raise ValueError("reported convergence not reproduced")
    after = compare(direct[0], beats[-1])
    if after[0] > 1.:
        raise ValueError("next full-field beat left the converged orbit")
    v = meta["original_inventory_m3"]
    if not math.isfinite(v) or v <= 0.:
        raise ValueError("invalid initial inventory")
    maxima = dict.fromkeys(LIMITS, 0.)
    audit_physics(initial, beats+direct, v, maxima)
    failed = [k for k, x in maxima.items() if x > LIMITS[k]]
    return {"schema": 1, "status": "fail" if failed else "pass", "failed": failed,
            "scope": "synthetic native full-field sampled periodic orbit and whole-beat exact checkpoint replay; not Floquet stability or clinical validation",
            "preparation_reduced_cycles": prep, "full_field_cycles": cycles,
            "stable_cycles": stable, "phase_comparisons": history, "next_beat_scaled_error": after[0],
            "channels": len(CHANNELS), "phases_per_beat": PHASES,
            "maxima": maxima, "limits": LIMITS, "exact_next_beat_replay": True,
            "sha256": {name: hashlib.sha256(data).hexdigest() for name, data in files.items()}}


def fault_tests(files):
    raw = files["history.csv"]
    rows = list(csv.reader(io.StringIO(raw.decode("utf-8"))))
    variants = []
    for name, value in (("artery_a_0", "-1"), ("heart_external", "1"), ("q_artery_in", "1"),
                        ("h_p_0", "1e9"), ("t1", "-1")):
        j = HEADER.index(name)
        old = rows[2][j]
        rows[2][j] = value
        out = io.StringIO()
        csv.writer(out).writerows(rows)
        variants.append(dict(files, **{"history.csv": out.getvalue().encode()}))
        rows[2][j] = old
    variants.extend((dict(files, **{"history.csv": b"\n".join(raw.splitlines()[:-1])}),
                     dict(files, **{"replay.chk": files["replay.chk"]+b"x"})))
    for bad in variants:
        try:
            r = audit(bad)
        except ValueError:
            continue
        if r["status"] != "fail":
            raise AssertionError("damaged periodic evidence passed")
    return len(variants)


def self_test():
    a = [dict.fromkeys(CHANNELS, 0.) for _ in range(PHASES)]
    b = [dict(r) for r in a]
    assert compare(a, b)[0] == 0.
    b[17]["artery_a_0"] = 2e-9
    assert compare(a, b)[0] > 1. and compare(a, b)[1:] == (18, "artery_a_0")
    b[17]["artery_a_0"] = 0.
    assert compare(a, b)[0] == 0.
    try:
        compare(a, b[:-1])
    except ValueError:
        pass
    else:
        raise AssertionError("incomplete beat accepted")
    print("independent phase comparison, interior drift and incomplete-beat regression passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
        raise SystemExit(0)
    if len(sys.argv) != 2:
        raise SystemExit("usage: verify_native_full_field_periodic.py evidence-directory")
    root = pathlib.Path(sys.argv[1])
    names = ("history.csv", "direct.csv", "replay.csv", "metadata.json", "converged.chk",
             "restored.chk", "direct.chk", "replay.chk")
    files = {name: (root/name).read_bytes() for name in names}
    report = audit(files)
    if report["status"] == "pass":
        report["fault_injections_rejected"] = fault_tests(files)
    text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    (root/"audit.json").write_text(text+"\n", encoding="utf-8")
    print(text)
    raise SystemExit(0 if report["status"] == "pass" else 1)
