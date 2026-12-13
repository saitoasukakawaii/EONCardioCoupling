#!/usr/bin/env python3
"""Independent phase-aligned full-field periodicity and flow ledger audit."""
import csv
import hashlib
import json
import math
import pathlib
import sys

def read(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        names = reader.fieldnames
        if not names or len(set(names)) != len(names):
            raise ValueError("invalid waveform columns")
        rows = [[float(row[name]) for name in names] for row in reader]
    if len(rows) != 40 or not all(math.isfinite(x) for row in rows for x in row):
        raise ValueError("incomplete or nonfinite phase grid")
    for i, row in enumerate(rows, 1):
        if abs(row[0] - .8*i/40) > 1e-14:
            raise ValueError("phase grid mismatch")
    return names, rows

def audit(a, b, metadata):
    names, x = read(a)
    other, y = read(b)
    if names != other or len(names) < 14:
        raise ValueError("mismatched waveform channels")
    info = json.loads(metadata.read_text(encoding="utf-8"))
    if info["cycles"] < 3 or info["stable_cycles"] < 2 or not info["next_beat_exact_replay"]:
        raise ValueError("missing convergence or replay receipt")
    abs_tol = [info["pressure_abs_pa"]]*4+[info["flow_abs_m3_s"]]*8+info["state_tolerances"]
    if len(abs_tol) != len(names)-1 or not all(math.isfinite(v) and v>0 for v in abs_tol):
        raise ValueError("invalid channel tolerances")
    relative = info["relative"]
    if not math.isfinite(relative) or relative<0:
        raise ValueError("invalid relative tolerance")
    worst = (0., "", 0.)
    mass = 0.
    for u,v in zip(x,y):
        if u[0] != v[0]:
            raise ValueError("mismatched phase")
        for k,(s,t,at) in enumerate(zip(u[1:],v[1:],abs_tol),1):
            error = abs(s-t)/(at+relative*max(abs(s),abs(t)))
            if error>worst[0]:
                worst = error,names[k],u[0]
        # Both phase-mean volumes must balance independently.
        for row in (u,v):
            q = dict(zip(names,row))
            for left,right in (("h_Ain","artery_in"),("artery_out","b_Aout"),
                               ("b_Vin","vein_in"),("vein_out","h_Vout")):
                mass=max(mass,abs(q["q_"+left]+q["q_"+right]))
    if worst[0]>1 or mass>1e-10 or abs(info["inventory_drift_m3"])>=1e-9:
        raise ValueError(f"periodic or mass audit failed: {worst}, {mass}")
    return {"status":"pass","scope":"synthetic native all-field periodic replay",
            "cycles":info["cycles"],"channels":len(names)-1,"phases":len(x),
            "max_scaled_error":worst[0],"worst_channel":worst[1],"worst_phase_s":worst[2],
            "max_bin_average_junction_flow_m3_s":mass,
            "inventory_drift_m3":info["inventory_drift_m3"],
            "previous_sha256":hashlib.sha256(a.read_bytes()).hexdigest(),
            "next_sha256":hashlib.sha256(b.read_bytes()).hexdigest()}

if __name__ == "__main__":
    result=audit(*(pathlib.Path(x) for x in sys.argv[1:4]))
    text=json.dumps(result,indent=2,sort_keys=True)
    pathlib.Path(sys.argv[4]).write_text(text+"\n",encoding="utf-8")
    print(text)
