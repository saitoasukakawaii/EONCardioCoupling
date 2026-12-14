#!/usr/bin/env python3
"""Independent full-beat FV and coupled energy audit on accepted raw evidence.

This qualifies a synthetic, serial, uniform elastic, ideal-valve BE/FV case.
No native solver imports. Native explicit replay and globally accepted fields
are distinguished; the acceptance correction is never called dissipation.
"""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

from fv_energy_math import cell, energy, pressure, self_test as fv_self_test
from verify_native_biventricular_beat import read, snapshot, audit as baseline_audit
from independent_archive_energy import audit as zero_audit

HEADER = ("k,mode,i,t0,t1,dx,rho,ref,beta,offset,cf,a0,q0,a1,q1,accepted_a,accepted_q,"
          "pred_a,pred_q,fa_l,fq_l,fa_r,fq_r,rhs_a,rhs_q,p_l,area_l,p_r,area_r,in_l,in_r,work_l,work_r").split(",")
LIMITS = {
    "coefficient": 1e-8, "area_rhs_m2_s": 1e-12, "momentum_rhs_m3_s2": 1e-11,
    "area_update_m2": 1e-15, "flow_update_m3_s": 1e-14, "cell_energy_j": 1e-12,
    "window_energy_j": 4e-12, "boundary_pressure_pa": 1e-5,
    "boundary_momentum_flux_m4_s2": 1e-12, "boundary_volume_m3": 2e-15,
    "junction_volume_m3": 1e-15, "pressure_work_j": 2e-12,
    "replay_volume_m3": 1e-15, "replay_work_j": 1e-12,
    "interface_work_j": 5e-11, "window_decomposition_j": 5e-12,
    "fv_contraction_l1_j": 2e-8, "acceptance_correction_l1_j": 2e-7,
    "interface_work_l1_j": 2e-8, "storage_telescoping_j": 2e-8,
    "system_energy_residual_j": 2e-7,
}
TERMS = ("accepted_storage_delta_j", "replay_storage_delta_j", "boundary_contraction_j",
         "interior_contraction_j", "source_contraction_j", "sampled_friction_dissipation_j",
         "boundary_pressure_work_j", "boundary_kinetic_transport_j",
         "flux_reconstruction_defect_j", "source_quadrature_difference_j",
         "acceptance_correction_j", "contraction_residual_j", "interface_work_residual_j")


def close(a, b, atol):
    return abs(a-b) <= atol+2e-8*max(abs(a), abs(b))


def read_group(iterator, k, mode):
    group = []
    for i in range(4):
        row = next(iterator, None)
        if row is None or None in row or any(x is None for x in row.values()):
            raise ValueError("missing or ragged FV beat row")
        if (row["k"], row["mode"], row["i"]) != (str(k), mode, str(i)):
            raise ValueError("FV window/vessel/cell identity or order mismatch")
        x = {name: float(row[name]) for name in HEADER[3:]}
        if not all(math.isfinite(v) for v in x.values()) or min(
                x["a0"], x["a1"], x["accepted_a"], x["pred_a"], x["area_l"], x["area_r"]) <= 0:
            raise ValueError("invalid FV beat cell")
        group.append(x)
    return group


def check_fv(beat, fv_data, zero):
    reader = csv.DictReader(io.StringIO(fv_data.decode("utf-8")))
    if reader.fieldnames != HEADER:
        raise ValueError("unexpected FV beat evidence schema")
    iterator = iter(reader)
    maxima = dict.fromkeys(LIMITS, 0.)
    sums = {mode: {term: [] for term in TERMS} for mode in ("artery", "vein")}
    interface_l1 = [[] for _ in range(4)]
    contraction_l1, correction_l1 = [], []
    initial, final = {}, {}
    previous = snapshot(beat[0], "full_")

    def measure(key, value):
        if not math.isfinite(value):
            raise ValueError("nonfinite FV beat residual")
        maxima[key] = max(maxima[key], abs(value))

    for k, row in enumerate(beat[1:], 1):
        current = snapshot(row, "full_")
        t0, t1 = row["t0"], row["t1"]
        dt = t1-t0
        if not (0. < dt <= .0008+1e-15):
            raise ValueError("invalid FV beat interval")
        for v, mode in enumerate(("artery", "vein")):
            venous = bool(v)
            group = read_group(iterator, k, mode)
            a = group[0]
            shared = ("t0", "t1", "dx", "rho", "ref", "beta", "offset", "cf",
                      "p_l", "area_l", "p_r", "area_r", "in_l", "in_r", "work_l", "work_r")
            if any(x[name] != a[name] for x in group for name in shared) or (a["t0"], a["t1"]) != (t0, t1):
                raise ValueError("FV receipt not on the accepted cardiac grid")
            ref = math.pi*(.005 if venous else .003)**2
            beta = 70000./9.*(.0005/.005)**3 if venous else 700000.*.0003/(.75*.003)
            offset = 0. if venous else 10000.
            cf = -2*11*math.pi*.004/1060.
            dx, rho = .025, 1060.
            rec, correction, accepted_delta, sampled = [], [], [], []
            for i, x in enumerate(group):
                j = 4*v+i
                if (x["a0"], x["q0"], x["accepted_a"], x["accepted_q"]) != (
                        previous["a"][j], previous["f"][j], current["a"][j], current["f"][j]):
                    raise ValueError("FV cells not bound to accepted full-field trajectory")
                if not close(x["a1"], x["accepted_a"], 1e-15) or not close(x["q1"], x["accepted_q"], 1e-13):
                    raise ValueError("explicit replay outside native full-field acceptance tolerance")
                if i and (x["fa_l"], x["fq_l"]) != (group[i-1]["fa_r"], group[i-1]["fq_r"]):
                    raise ValueError("interior FV face flux discontinuity")
                for name, expected in (("dx", dx), ("rho", rho), ("ref", ref), ("beta", beta),
                                       ("offset", offset), ("cf", cf)):
                    measure("coefficient", x[name]-expected)
                u = x["pred_q"]/x["pred_a"]
                source = cf*u
                r = cell(dt, dx, rho, ref, beta, offset, venous,
                         x["a0"], x["q0"], x["a1"], x["q1"],
                         x["fa_l"], x["fq_l"], x["fa_r"], x["fq_r"], source)
                measure("area_rhs_m2_s", x["rhs_a"]-(x["fa_l"]-x["fa_r"])/dx)
                measure("momentum_rhs_m3_s2", x["rhs_q"]-((x["fq_l"]-x["fq_r"])/dx+source))
                measure("area_update_m2", r["area_residual"])
                measure("flow_update_m3_s", r["flow_residual"])
                measure("cell_energy_j", r["energy_residual"])
                def h(area, flow):
                    return dx*energy(area, flow, ref, beta, offset, rho, venous)
                h0, hr, ha = h(x["a0"], x["q0"]), h(x["a1"], x["q1"]), h(x["accepted_a"], x["accepted_q"])
                if k == 1:
                    initial[(mode, i)] = h0
                final[(mode, i)] = ha
                accepted_delta.append(ha-h0)
                correction.append(ha-hr)
                rec.append(r)
                sampled.append(-dt*dx*rho*cf*u*u)
            boundary = rec[0]["left"]-rec[-1]["right"]
            interior = math.fsum(rec[j]["left"]-rec[j-1]["right"] for j in range(1, 4))
            source = math.fsum(r["source"] for r in rec)
            replay_delta = math.fsum(r["energy_change"] for r in rec)
            residual = replay_delta-boundary-interior-source
            measure("window_energy_j", residual)
            contraction_l1.append(abs(residual))
            corr = math.fsum(correction)
            correction_l1.extend(map(abs, correction))
            diss = math.fsum(sampled)
            pw, kw, interface = [], [], []
            for local, suffix, flow, momentum, sign in (
                    (0, "l", a["fa_l"], a["fq_l"], 1.),
                    (1, "r", group[-1]["fa_r"], group[-1]["fq_r"], -1.)):
                j = 2*v+local
                area, p = a["area_"+suffix], a["p_"+suffix]
                volume, work = a["in_"+suffix], a["work_"+suffix]
                ratio = area/ref
                phi = (beta/rho*area*((10/11)*ratio**10-3*ratio**(-1.5)) if venous
                       else beta*area**1.5/(3*rho*math.sqrt(ref)))
                measure("boundary_pressure_pa", p-pressure(area, ref, beta, offset, venous))
                measure("boundary_pressure_pa", p-current["p"][j])
                measure("boundary_momentum_flux_m4_s2", momentum-flow*flow/area-phi)
                measure("boundary_volume_m3", volume-sign*dt*flow)
                measure("replay_volume_m3", volume-current["q"][2+j])
                measure("replay_work_j", work-current["work"][j])
                zero_exchange = current["q"][(0, 6, 7, 1)[j]]
                measure("junction_volume_m3", volume+zero_exchange)
                measure("pressure_work_j", work-p*volume)
                mismatch = current["p"][j]*zero_exchange+work
                measure("interface_work_j", mismatch)
                interface_l1[j].append(abs(mismatch))
                interface.append(mismatch)
                pw.append(work)
                kw.append(.5*rho*(flow/area)**2*volume)
            pw, kw = math.fsum(pw), math.fsum(kw)
            defect = pw+kw-boundary-interior
            source_delta = source+diss
            delta = math.fsum(accepted_delta)
            measure("window_decomposition_j", delta-(pw+kw-diss-defect+source_delta+corr+residual))
            vals = (delta, replay_delta, boundary, interior, source, diss, pw, kw,
                    defect, source_delta, corr, residual, math.fsum(interface))
            for name, val in zip(TERMS, vals):
                sums[mode][name].append(val)
        previous = current
    if next(iterator, None) is not None:
        raise ValueError("trailing or duplicated FV beat data")
    vessels = {m: {key: math.fsum(values) for key, values in terms.items()} for m, terms in sums.items()}
    for mode, vals in vessels.items():
        direct = math.fsum(final[(mode,i)]-initial[(mode,i)] for i in range(4))
        measure("storage_telescoping_j", vals["accepted_storage_delta_j"]-direct)
        vals["endpoint_storage_delta_j"] = direct
    measure("fv_contraction_l1_j", math.fsum(contraction_l1))
    measure("acceptance_correction_l1_j", math.fsum(correction_l1))
    for errors in interface_l1:
        measure("interface_work_l1_j", math.fsum(errors))
    fv = {key: math.fsum(v[key] for v in vessels.values()) for key in TERMS}
    domains = zero["trajectories"]["full"]["domains"]
    zd = {key: math.fsum(d[key] for d in domains.values()) for key in
          ("storage_delta_j", "active_input_j", "be_dissipation_j", "resistive_dissipation_j",
           "port_work_j", "energy_residual_j")}
    # A closed mass loop need not have zero kinetic-energy transport across a
    # static-pressure coupling interface. Keep all terms, including signed
    # interface work mismatch and the independently measured acceptance correction.
    mismatch = zd["port_work_j"]+fv["boundary_pressure_work_j"]
    total_delta = zd["storage_delta_j"]+math.fsum(v["endpoint_storage_delta_j"] for v in vessels.values())
    residual = math.fsum((total_delta, -zd["active_input_j"], zd["be_dissipation_j"],
        zd["resistive_dissipation_j"], fv["sampled_friction_dissipation_j"], fv["flux_reconstruction_defect_j"],
        -fv["source_quadrature_difference_j"], -fv["boundary_kinetic_transport_j"],
        -fv["acceptance_correction_j"], -mismatch))
    measure("system_energy_residual_j", residual)
    failed = [name for name, value in maxima.items() if value > LIMITS[name]]
    return {"schema": 1, "status": "fail" if failed else "pass", "failed": failed,
            "scope": "synthetic one-beat full-field 0D BE and uniform elastic FV discrete energy accounting; not entropy, periodicity or physiology qualification",
            "windows": len(beat)-1, "fv_sha256": hashlib.sha256(fv_data).hexdigest(),
            "maxima": maxima, "limits": LIMITS, "vessels": vessels, "fv_total": fv, "zero_total": zd,
            "interface_l1_j": [math.fsum(x) for x in interface_l1],
            "system": {"storage_delta_j": total_delta, "interface_work_mismatch_j": mismatch,
                       "energy_residual_j": residual,
                       "zero_plus_fv_contraction_residual_j": zd["energy_residual_j"]+fv["contraction_residual_j"]}}


def audit(beat_bytes, original, fv_bytes):
    baseline = baseline_audit(beat_bytes)
    if baseline["status"] != "pass":
        raise ValueError("baseline beat did not pass")
    zero = zero_audit(beat_bytes, original)
    if zero["status"] != "pass":
        raise ValueError("independent 0D beat did not pass")
    beat = list(read(beat_bytes))
    report = check_fv(beat, fv_bytes, zero)
    report["beat_sha256"] = hashlib.sha256(beat_bytes).hexdigest()
    return report, beat, zero


def faults(beat, fv_data, zero):
    rows = list(csv.reader(io.StringIO(fv_data.decode("utf-8"))))
    cases = []
    for key, value in (("accepted_a", "-1"), ("a0", "1"), ("fa_l", "1"),
                       ("pred_q", "1"), ("work_l", "1"), ("t0", "0.79")):
        old = rows[1][HEADER.index(key)]
        rows[1][HEADER.index(key)] = value
        out = io.StringIO()
        csv.writer(out).writerows(rows)
        cases.append(out.getvalue().encode())
        rows[1][HEADER.index(key)] = old
    cases.append(b"\n".join(fv_data.splitlines()[:-1]))
    for damaged in cases:
        try:
            report = check_fv(beat, damaged, zero)
        except ValueError:
            continue
        if report["status"] != "fail":
            raise AssertionError("damaged FV beat evidence passed")
    return len(cases)


def main():
    if sys.argv[1:] == ["--self-test"]:
        fv_self_test()
        assert close(1e-4, 1e-4+1e-13, 1e-15)
        assert not close(1e-4, 1e-4+1e-8, 1e-15)
        print("FV replay tolerance checks passed")
        return
    if len(sys.argv) != 5:
        raise SystemExit("usage: verify_native_fv_beat.py beat.csv beat_audit.json fv.csv output.json")
    paths = [pathlib.Path(p).resolve() for p in sys.argv[1:]]
    if len(set(paths)) != 4:
        raise ValueError("input/output evidence paths must be distinct")
    beat_bytes = paths[0].read_bytes()
    original = json.loads(paths[1].read_text(encoding="utf-8"))
    fv_bytes = paths[2].read_bytes()
    report, beat, zero = audit(beat_bytes, original, fv_bytes)
    if report["status"] == "pass":
        report["fault_injections_rejected"] = faults(beat, fv_bytes, zero)
    report["baseline_receipt_sha256"] = hashlib.sha256(paths[1].read_bytes()).hexdigest()
    text = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    paths[3].write_text(text+"\n", encoding="utf-8")
    print(text)
    raise SystemExit(0 if report["status"] == "pass" else 1)


if __name__ == "__main__":
    main()
