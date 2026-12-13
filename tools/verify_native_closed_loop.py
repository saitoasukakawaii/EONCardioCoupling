#!/usr/bin/env python3
"""Independent CSV audit; does not call the C++ solver or read its residuals."""
import csv
import hashlib
import json
import math
import pathlib
import sys

def audit(path):
    maxima = {"domain_m3": 0., "junction_m3": 0., "inventory_m3": 0.}
    domains = (("h_Ain", "h_Vout"), ("artery_in", "artery_out", "vein_in", "vein_out"),
               ("b_Aout", "b_Vin"))
    junctions = (("h_Ain", "artery_in"), ("artery_out", "b_Aout"),
                 ("b_Vin", "vein_in"), ("vein_out", "h_Vout"))
    steps, rejected, last, arterial, venous = 0, 0, 0., 0., 0.
    previous = [0., 0., 0.]
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            v = {name: float(value) for name, value in row.items()}
            if not all(math.isfinite(x) for x in v.values()):
                raise ValueError("nonfinite raw sample")
            if v["t0"] != last or v["t1"] <= last or v["t1"] > .8:
                raise ValueError("time continuity failure")
            if v["rejected"] < 0 or not v["rejected"].is_integer():
                raise ValueError("invalid rejection count")
            after = [v[f"v{i}_after"] for i in range(3)]
            before = [v[f"v{i}_before"] for i in range(3)]
            if before != previous:
                raise ValueError("inventory continuity failure")
            for i, names in enumerate(domains):
                residual = after[i] - before[i] - math.fsum(v[n] for n in names)
                maxima["domain_m3"] = max(maxima["domain_m3"], abs(residual))
            for names in junctions:
                maxima["junction_m3"] = max(maxima["junction_m3"], abs(math.fsum(v[n] for n in names)))
            maxima["inventory_m3"] = max(maxima["inventory_m3"], abs(math.fsum(after)))
            arterial += v["artery_in"]
            venous -= v["vein_out"]
            steps += 1
            rejected += int(v["rejected"])
            last, previous = v["t1"], after
    if steps < 2000 or last != .8 or arterial <= 0 or venous <= 0:
        raise ValueError("incomplete beat or reverse net transport")
    limits = {"domain_m3": 1e-12, "junction_m3": 1e-12, "inventory_m3": 1e-10}
    if any(maxima[name] >= limit for name, limit in limits.items()):
        raise ValueError(f"native ledger failed: {maxima}")
    return {"schema": 1, "status": "pass", "scope": "synthetic native one-period numerical qualification",
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "steps": steps, "rejected": rejected, "end_s": last, "maxima": maxima, "limits": limits,
            "arterial_ml": arterial*1e6, "venous_ml": venous*1e6}

if __name__ == "__main__":
    result = audit(pathlib.Path(sys.argv[1]))
    text = json.dumps(result, indent=2, sort_keys=True)
    pathlib.Path(sys.argv[2]).write_text(text+"\n", encoding="utf-8")
    print(text)
