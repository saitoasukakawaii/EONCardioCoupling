#!/usr/bin/env python3
"""Audit raw native FV replay and solved-cell evidence without solver imports."""
import csv
import hashlib
import io
import math
import sys

PORT_FIELDS = "mode,k,step,port,t0,t1,pressure_pa,outward_volume_m3,outward_work_j".split(",")
CELL_FIELDS = "mode,k,step,vessel,cell,area_before,flow_before,area_after,flow_after,solved_area,solved_flow".split(",")
DX = (.055/4, .085/4, .115/4)
LIMITS = {
    "command_pa": 1e-8,
    "substep_pressure_work_j": 2e-12,
    "substep_inventory_m3": 2e-15,
    "window_inventory_m3": 2e-15,
    "window_replay_volume_m3": 2e-15,
    "window_replay_work_j": 2e-12,
    "solved_inventory_m3": 2e-15,
    "area_error_m2": 1e-12,
    "flow_error_m3_s": 1e-11,
    "reported_area_error_m2": 1e-16,
    "reported_flow_error_m3_s": 1e-14,
    "cumulative_inventory_m3": 2e-13,
}


def records(data, fields):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames != fields:
        raise ValueError("invalid raw evidence header")
    for row in reader:
        if None in row or any(v is None for v in row.values()):
            raise ValueError("invalid raw evidence row")
        yield row


def take(iterator, fields, index):
    row = next(iterator, None)
    if row is None or tuple(row[k] for k in fields[:len(index)]) != tuple(map(str, index)):
        raise ValueError("missing, duplicate or out-of-order raw sample")
    x = {k: float(row[k]) for k in fields[len(index):]}
    if not all(math.isfinite(v) for v in x.values()):
        raise ValueError("nonfinite raw sample")
    return x


def audit_raw(summary_data, ports_data, cells_data):
    # Caller must first validate the existing summary schema and RCR recurrence.
    windows = list(csv.DictReader(io.StringIO(summary_data.decode("utf-8"))))
    if len(windows) != 36:
        raise ValueError("invalid summary row count")
    ports = iter(records(ports_data, PORT_FIELDS))
    cells = iter(records(cells_data, CELL_FIELDS))
    maxima = dict.fromkeys(LIMITS, 0.)
    counts = {"ports": 0, "cells": 0}

    def measure(key, residual):
        if not math.isfinite(residual):
            raise ValueError("nonfinite raw residual")
        maxima[key] = max(maxima[key], abs(residual))

    for m, mode in enumerate(("held", "linear")):
        previous = None
        previous_solved = None
        cumulative = []
        initial = None
        for k in range(6):
            group = windows[18*m+3*k:18*m+3*k+3]
            if any((r["mode"], r["k"], r["port"]) != (mode, str(k), str(i)) for i,r in enumerate(group)):
                raise ValueError("summary indices")
            g = [{key:float(r[key]) for key in ("t0","t1","n1","p0","p1","ref_q1d","ref_work","v1_before","v1_after","max_area_error","max_flow_error")} for r in group]
            t0,t1 = g[0]["t0"],g[0]["t1"]
            n = int(g[0]["n1"])
            if n != g[0]["n1"] or not (1 < n < 32) or not t1 > t0:
                raise ValueError("invalid summary grid")
            h = t1-t0
            slack = 32*sys.float_info.epsilon*max(abs(t0),abs(t1),h)
            volume = [[],[],[]]
            work = [[],[],[]]
            max_a = max_q = 0.
            for j in range(n):
                start = t0+h*(j/n)
                end = t1 if j+1 == n else t0+h*((j+1)/n)
                inward = []
                for i in range(3):
                    x = take(ports, PORT_FIELDS, (mode,k,j,i))
                    counts["ports"] += 1
                    if abs(x["t0"]-start)>slack or abs(x["t1"]-end)>slack or not x["t1"]>x["t0"]:
                        raise ValueError("raw port time grid mismatch")
                    a = ((x["t0"]-t0)+.5*(x["t1"]-x["t0"]))/h
                    p = g[i]["p1"] if mode=="held" else (1-a)*g[i]["p0"]+a*g[i]["p1"]
                    measure("command_pa",x["pressure_pa"]-p)
                    v = -x["outward_volume_m3"]
                    w = -x["outward_work_j"]
                    measure("substep_pressure_work_j",w-p*v)
                    volume[i].append(v)
                    work[i].append(w)
                    inward.append(v)
                if j == 0:
                    previous = previous_solved
                before, after, solved, history, solved_history = [], [], [], [], []
                for vessel,dx in enumerate(DX):
                    for cell in range(4):
                        x = take(cells, CELL_FIELDS, (mode,k,j,vessel,cell))
                        counts["cells"] += 1
                        if min(x["area_before"],x["area_after"],x["solved_area"]) <= 0:
                            raise ValueError("nonpositive raw FV area")
                        if previous is not None and (x["area_before"],x["flow_before"]) != previous[4*vessel+cell]:
                            raise ValueError("FV accepted replay history discontinuity")
                        before.append(dx*x["area_before"])
                        after.append(dx*x["area_after"])
                        solved.append(dx*x["solved_area"])
                        history.append((x["area_after"],x["flow_after"]))
                        solved_history.append((x["solved_area"],x["solved_flow"]))
                        max_a = max(max_a,abs(x["area_after"]-x["solved_area"]))
                        max_q = max(max_q,abs(x["flow_after"]-x["solved_flow"]))
                previous = history
                v_before,v_after = math.fsum(before),math.fsum(after)
                measure("substep_inventory_m3",v_after-v_before-math.fsum(inward))
                cumulative.extend(inward)
                if initial is None:
                    initial = v_before
                measure("cumulative_inventory_m3",v_after-initial-math.fsum(cumulative))
                if j==0:
                    measure("window_inventory_m3",v_before-g[0]["v1_before"])
                if j+1==n:
                    previous_solved = solved_history
                    measure("window_inventory_m3",v_after-g[0]["v1_after"])
                    measure("solved_inventory_m3",math.fsum(solved)-g[0]["v1_after"])
            for i in range(3):
                measure("window_replay_volume_m3",math.fsum(volume[i])-g[i]["ref_q1d"])
                measure("window_replay_work_j",math.fsum(work[i])-g[i]["ref_work"])
            measure("area_error_m2",max_a)
            measure("flow_error_m3_s",max_q)
            measure("reported_area_error_m2",max_a-g[0]["max_area_error"])
            measure("reported_flow_error_m3_s",max_q-g[0]["max_flow_error"])
    if next(ports,None) is not None or next(cells,None) is not None:
        raise ValueError("extra raw evidence")
    failed = [key for key,value in maxima.items() if value>LIMITS[key]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,
            "limits":LIMITS,"maxima":maxima,"counts":counts,
            "ports_sha256":hashlib.sha256(ports_data).hexdigest(),
            "cells_sha256":hashlib.sha256(cells_data).hexdigest()}


def fault_injection(summary, ports, cells):
    """Mutate copies of actual evidence, never the original receipt."""
    def mutate(data, fields, key, value):
        rows = list(csv.reader(io.StringIO(data.decode("utf-8"))))
        rows[1][fields.index(key)] = str(value)
        out = io.StringIO()
        csv.writer(out).writerows(rows)
        return out.getvalue().encode()
    variants = [
        (mutate(ports,PORT_FIELDS,"pressure_pa",0),cells),
        (mutate(ports,PORT_FIELDS,"outward_work_j",1),cells),
        (mutate(ports,PORT_FIELDS,"outward_volume_m3",1),cells),
        (ports,mutate(cells,CELL_FIELDS,"solved_area",1)),
        (ports,mutate(cells,CELL_FIELDS,"area_after",-1)),
        (ports,mutate(cells,CELL_FIELDS,"flow_before","nan")),
        (b"\n".join(ports.splitlines()[:-1]),cells),
        (ports,cells.replace(b"mode,k,",b"mode,mode,",1)),
        (ports,mutate(cells,CELL_FIELDS,"cell",1)),
    ]
    for bad_ports,bad_cells in variants:
        try:
            result = audit_raw(summary,bad_ports,bad_cells)
        except ValueError:
            continue
        if result["status"]!="fail":
            raise AssertionError("raw evidence fault passed")
    return len(variants)
