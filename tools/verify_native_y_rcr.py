#!/usr/bin/env python3
"""Independent BE/RCR and native Y exchange audit; no solver imports."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

PA_PER_MMHG = 133.322387415
STEP = .00005
WINDOWS = 64
FIXED = (10400., 9700., 9400.)
E = (.5, .7, .9)
R1 = (.3, .4, .5)
R2 = (.7, .8, .9)
FIELDS = ["mode", "k", "t0", "t1", "v1_before", "v1_after"] + [
    f"{name}_{i}" for i in range(3)
    for name in ("p0", "p1", "s0", "s1", "v0", "v1", "external", "q0d", "q1d", "work")
]
# Limits declared before numerical execution. Volume columns contain
# integrated inward volume in m3, NOT instantaneous flow.
LIMITS = {
    "storage_pressure_mmhg": 1e-6,
    "port_volume_m3": 2e-15,
    "reservoir_volume_m3": 2e-15,
    "compliance_volume_m3": 2e-12,
    "domain_volume_m3": 2e-15,
    "junction_volume_m3": 1e-15,
    "native_volume_m3": 2e-15,
    "global_volume_m3": 2e-13,
    "native_pressure_work_j": 2e-12,
}


def audit_bytes(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames != FIELDS:
        raise ValueError("unexpected or duplicate evidence columns")
    maxima = {key: 0. for key in LIMITS}
    summary = {}
    row_count = 0
    for row in reader:
        if row_count >= 2 * WINDOWS or None in row or any(v is None for v in row.values()):
            raise ValueError("invalid evidence row count or shape")
        mode = ("held", "linear")[row_count // WINDOWS]
        k = row_count % WINDOWS
        if row["mode"] != mode or row["k"] != str(k):
            raise ValueError("invalid mode or step index")
        x = {name: float(row[name]) for name in FIELDS[2:]}
        if not all(math.isfinite(v) for v in x.values()):
            raise ValueError("nonfinite evidence")
        t0, t1 = x["t0"], x["t1"]
        if t0 != k * STEP or t1 != (k + 1) * STEP or t1 <= t0:
            raise ValueError("unexpected accepted time grid")
        h = t1 - t0
        if min(x["v1_before"], x["v1_after"]) <= 0.:
            raise ValueError("nonpositive native inventory")
        if k == 0:
            initial = x["v1_before"]
            initial_storage = [x[f"v0_{i}"] for i in range(3)]
            if any(abs(v) > 1e-15 for v in initial_storage):
                raise ValueError("unexpected initial 0D storage change")
            external = [0.] * 3
            native_exchange = [0.] * 3
        elif x["v1_before"] != previous["v1_after"]:
            raise ValueError("native inventory discontinuity")
        def measure(key, residual):
            if not math.isfinite(residual):
                raise ValueError("nonfinite reconstructed residual")
            maxima[key] = max(maxima[key], abs(residual))
        for i in range(3):
            p0, p1, s0, s1, v0, v1, ext, q0, q1, work = (
                x[f"{name}_{i}"] for name in
                ("p0", "p1", "s0", "s1", "v0", "v1", "external", "q0d", "q1d", "work"))
            if k == 0:
                if p0 != 10000. or abs(s0 - 10000./PA_PER_MMHG) > 1e-6:
                    raise ValueError("unexpected initial RCR pressures")
            elif (p0, s0, v0) != (previous[f"p1_{i}"], previous[f"s1_{i}"], previous[f"v1_{i}"]):
                raise ValueError("0D/port predecessor discontinuity")
            # Single BE step: C*(S1-S0)/h = (P1-S1)/R1 + (F-S1)/R2.
            # The 0D adapter uses the right endpoint for either waveform.
            p = p1 / PA_PER_MMHG
            f = FIXED[i] / PA_PER_MMHG
            c = 1. / E[i]
            s = (c*s0 + h*(p/R1[i] + f/R2[i])) / (c + h*(1./R1[i] + 1./R2[i]))
            measure("storage_pressure_mmhg", s1-s)
            measure("port_volume_m3", q0-h*(p-s)/R1[i]*1e-6)
            measure("reservoir_volume_m3", ext-h*(f-s)/R2[i]*1e-6)
            measure("compliance_volume_m3", v1-v0-c*(s1-s0)*1e-6)
            measure("domain_volume_m3", v1-v0-q0-ext)
            measure("junction_volume_m3", q0+q1)
            # One native FV step, constant command or ramp midpoint.
            p_native = p1 if mode == "held" else .5*(p0+p1)
            measure("native_pressure_work_j", work-p_native*q1)
            external[i] += ext
            native_exchange[i] += q1
        measure("native_volume_m3", x["v1_after"]-x["v1_before"]-
                math.fsum(x[f"q1d_{i}"] for i in range(3)))
        measure("global_volume_m3", x["v1_after"]-initial+
                math.fsum(x[f"v1_{i}"]-initial_storage[i] for i in range(3))-math.fsum(external))
        previous = x
        row_count += 1
        if k == WINDOWS-1:
            # The driving reservoirs must not constitute a trivial zero-flow case.
            if not (external[0] > 0. and external[1] < 0. and external[2] < 0.
                    and max(abs(v) for v in native_exchange) > 1e-13):
                raise ValueError("missing driven native exchange")
            summary[mode] = {"external_volume_m3": external,
                             "native_port_volume_m3": native_exchange,
                             "steps": WINDOWS, "end_s": t1}
    if row_count != 2 * WINDOWS:
        raise ValueError("incomplete qualification")
    failed = [key for key, value in maxima.items() if value > LIMITS[key]]
    return {"schema": 1, "scope": "synthetic native Y with three BE RCR circuits",
            "status": "fail" if failed else "pass", "failed": failed,
            "sha256": hashlib.sha256(data).hexdigest(), "maxima": maxima,
            "limits": LIMITS, "cases": summary}


def self_test():
    # Arithmetic fixture only; not a native qualification receipt.
    out = io.StringIO()
    writer = csv.writer(out)
    writer.writerow(FIELDS)
    for mode in ("held", "linear"):
        p0 = [10000.] * 3
        s0 = [10000./PA_PER_MMHG] * 3
        v0 = [0.] * 3
        inventory = 1e-5
        for k in range(WINDOWS):
            t0, t1 = k*STEP, (k+1)*STEP
            h = t1-t0
            p1 = [10000.+x*(k+1)/WINDOWS for x in (50., -20., -40.)]
            cols, qnative = [], []
            for i in range(3):
                c = 1./E[i]
                p, f = p1[i]/PA_PER_MMHG, FIXED[i]/PA_PER_MMHG
                s1 = (c*s0[i]+h*(p/R1[i]+f/R2[i]))/(c+h*(1./R1[i]+1./R2[i]))
                q0 = h*(p-s1)/R1[i]*1e-6
                ext = h*(f-s1)/R2[i]*1e-6
                q1 = -q0
                v1 = v0[i]+q0+ext
                work = q1*(p1[i] if mode=="held" else .5*(p0[i]+p1[i]))
                cols.extend((p0[i],p1[i],s0[i],s1,v0[i],v1,ext,q0,q1,work))
                qnative.append(q1)
                s0[i], v0[i] = s1, v1
            new_inventory = inventory+math.fsum(qnative)
            writer.writerow([mode,k,t0,t1,inventory,new_inventory]+cols)
            p0, inventory = p1, new_inventory
    data = out.getvalue().encode()
    if audit_bytes(data)["status"] != "pass":
        raise AssertionError("valid arithmetic fixture rejected")
    records = list(csv.reader(io.StringIO(data.decode())))
    records[10][FIELDS.index("q1d_0")] = str(float(records[10][FIELDS.index("q1d_0")])+1e-10)
    mutated = io.StringIO()
    csv.writer(mutated).writerows(records)
    if audit_bytes(mutated.getvalue().encode())["status"] != "fail":
        raise AssertionError("corrupted exchange passed")
    for bad in (b"\n".join(data.splitlines()[:-1]), data.replace(b"mode,k,", b"mode,mode,", 1)):
        try:
            audit_bytes(bad)
        except ValueError:
            continue
        raise AssertionError("malformed evidence passed")
    print("Y/RCR independent audit arithmetic and fault injection passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    else:
        if len(sys.argv) != 3:
            raise SystemExit("usage: verify_native_y_rcr.py evidence.csv report.json")
        result = audit_bytes(pathlib.Path(sys.argv[1]).read_bytes())
        text = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
        pathlib.Path(sys.argv[2]).write_text(text+"\n", encoding="utf-8")
        print(text)
        raise SystemExit(0 if result["status"] == "pass" else 1)
