#!/usr/bin/env python3
"""Export phase-aligned instantaneous native periodic waveforms at fixed sites.

Inputs are the original eon-multiscale periodic outputs, bound by a mapping
manifest. No solver, resampling in time, phase fit, or boundary extrapolation.
"""
import bisect
import csv
import io
import json
import math
import os
import pathlib
import shutil
import sys
import tempfile

from verify_literature_refinement import (nonempty, positive, read_bound,
    reject_constant, sha256, unique_object, write_report)

ROLES = ("complete", "periodic", "previous", "last", "channels", "labels")
KINDS = {"pressure": "pressure_pa", "flow": "flow_m3_s", "area": "area_m2"}
UNITS = {"pressure": "Pa", "flow": "m3/s", "area": "m2"}


def json_bytes(raw):
    return json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_constant)


def table(raw, header):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    if reader.fieldnames != header or len(set(header)) != len(header):
        raise ValueError("unexpected or ambiguous CSV header")
    rows = list(reader)
    if not rows or any(None in r or None in r.values() for r in rows):
        raise ValueError("missing or malformed CSV rows")
    return rows


def finite(x):
    if isinstance(x, bool):
        raise ValueError("boolean is not a numeric value")
    y = float(x)
    if not math.isfinite(y):
        raise ValueError("nonfinite value")
    return y


def integer(x, minimum=0):
    if type(x) is not int or x < minimum:
        raise ValueError("invalid integer metadata")
    return x


def index(text):
    if not isinstance(text, str) or not text.isascii() or not text.isdigit():
        raise ValueError("invalid cell/domain index")
    value = int(text)
    if str(value) != text:
        raise ValueError("noncanonical cell/domain index")
    return value


def keyed(rows):
    result = {}
    for row in rows:
        name = nonempty(row["channel"])
        if name in result or name == "phase_s":
            raise ValueError("duplicate or reserved channel")
        result[name] = row
    return result


def phase_rows(raw, names, phases, period):
    rows = table(raw, ["phase_s", *names])
    if len(rows) != phases:
        raise ValueError("incomplete periodic beat")
    result = []
    for j, row in enumerate(rows):
        t = finite(row["phase_s"])
        expected = period * ((j+1)/phases)
        if abs(t-expected) > 8*math.ulp(expected):
            raise ValueError("unexpected native periodic phase grid")
        if t <= 0 or (result and t <= result[-1]["phase_s"]):
            raise ValueError("non-increasing periodic phase grid")
        result.append({k: finite(v) for k, v in row.items()})
    return result


def locate(spec, channels, labels):
    """Map an instantaneous point field; interval-mean port flow is excluded."""
    kind = spec["kind"]
    if kind not in KINDS:
        raise ValueError("unsupported observation kind")
    domain = str(integer(spec["domain"]))
    obj = nonempty(spec["object"])
    expected = {"name", "kind", "domain", "object", "site"}
    if "x_m" in spec:
        expected.add("x_m")
    if set(spec) != expected:
        raise ValueError("unexpected observation fields")
    nonempty(spec["site"])
    candidates = [(name, labels[name]) for name, ch in channels.items()
                  if ch["kind"] == KINDS[kind] and labels[name]["domain"] == domain
                  and labels[name]["object"] == obj]
    if "x_m" not in spec:
        points = [name for name, l in candidates if l["cell"] == "" and l["x_m"] == ""]
        if len(points) != 1 or kind == "area":
            raise ValueError("ambiguous or missing lumped instantaneous observation")
        return [(points[0], 1.)]
    x = spec["x_m"]
    if isinstance(x, bool) or not isinstance(x, (int, float)):
        raise ValueError("x_m must be an explicit numeric physical coordinate")
    x = finite(x)
    if x < 0 or not candidates:
        raise ValueError("invalid or missing vessel observation")
    cells = sorted((index(l["cell"]), finite(l["x_m"]), name) for name, l in candidates)
    if [i for i, _, _ in cells] != list(range(len(cells))):
        raise ValueError("missing or duplicate vessel cells")
    xs = [position for _, position, _ in cells]
    if xs[0] < 0 or any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError("invalid physical mesh coordinates")
    i = bisect.bisect_left(xs, x)
    if i < len(xs) and xs[i] == x:
        return [(cells[i][2], 1.)]
    if i == 0 or i == len(xs):
        raise ValueError("observation outside cell-centre support; no extrapolation")
    w = (x-xs[i-1])/(xs[i]-xs[i-1])
    return [(cells[i-1][2], 1.-w), (cells[i][2], w)]


def export(manifest):
    raw = manifest.read_bytes()
    s = json_bytes(raw)
    if type(s["schema"]) is not int or s["schema"] != 1:
        raise ValueError("unsupported observation manifest schema")
    case = nonempty(s["case_id"])
    if set(s["inputs"]) != set(ROLES):
        raise ValueError("exact native periodic input set required")
    inputs = {k: read_bound(manifest.parent, v) for k, v in s["inputs"].items()}
    if len({manifest.resolve(), *(p for p, _ in inputs.values())}) != len(ROLES)+1:
        raise ValueError("aliased periodic inputs")
    def data(k):
        return inputs[k][1]
    done, meta = json_bytes(data("complete")), json_bytes(data("periodic"))
    if (done.get("status") != "completed" or done.get("mode") != "periodic"
            or done.get("converged") is not True or meta.get("converged") is not True
            or meta.get("previous_available") is not True):
        raise ValueError("native periodic run incomplete or unconverged")
    cycles = integer(meta["cycles"], 2)
    stable = integer(meta["stable_cycles"], 1)
    if stable >= cycles or stable < integer(meta["required_stable_cycles"], 1):
        raise ValueError("inconsistent periodic stability count")
    period = positive(meta["period_s"])
    phases = integer(meta["phases"], 2)
    relative = meta["relative"]
    if isinstance(relative, bool) or not isinstance(relative, (int, float)) or finite(relative) < 0:
        raise ValueError("invalid relative periodic tolerance")
    channels = keyed(table(data("channels"), ["channel", "kind", "abs_tol", "junction"]))
    labels = keyed(table(data("labels"), ["channel", "domain", "object", "cell", "x_m"]))
    if set(channels) != set(labels):
        raise ValueError("periodic channel and label identity mismatch")
    tolerances = {k: positive(finite(v["abs_tol"])) for k, v in channels.items()}
    previous = phase_rows(data("previous"), list(channels), phases, period)
    last = phase_rows(data("last"), list(channels), phases, period)
    if [r["phase_s"] for r in previous] != [r["phase_s"] for r in last]:
        raise ValueError("previous and last beats have different phase grids")
    worst = 0.
    for a, b in zip(previous, last):
        for k, tol in tolerances.items():
            scale = tol + relative*max(abs(a[k]), abs(b[k]))
            error = abs(b[k]-a[k])/scale
            if not math.isfinite(scale) or not math.isfinite(error):
                raise ValueError("invalid periodic error scale")
            worst = max(worst, error)
    declared = meta["worst_scaled_error"]
    if (isinstance(declared, bool) or not isinstance(declared, (int, float))
            or not math.isclose(worst, finite(declared), rel_tol=1e-10, abs_tol=1e-12)
            or worst > 1):
        raise ValueError("independent consecutive-beat convergence check failed")
    mapping = {}
    kinds = set()
    for spec in s["observations"]:
        name = nonempty(spec["name"])
        if name == "phase_s" or name in mapping:
            raise ValueError("duplicate or reserved observation name")
        weights = locate(spec, channels, labels)
        kinds.add(spec["kind"])
        mapping[name] = {"kind": spec["kind"], "unit": UNITS[spec["kind"]],
                         "site": spec["site"], "selector": spec,
                         "weights": [{"channel": k, "weight": w} for k, w in weights]}
    if not {"pressure", "flow"}.issubset(kinds):
        raise ValueError("at least pressure and flow observations are required")

    # The preceding accepted beat's last endpoint is the actual initial
    # state of the last beat. Never copy the last beat's own endpoint or
    # treat interval-averaged interface flow as an instantaneous sample.
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(["phase_s", *mapping])
    for i, row in enumerate([previous[-1], *last]):
        t = 0. if i == 0 else period*(i/phases)
        values = []
        for m in mapping.values():
            values.append(finite(math.fsum(row[v["channel"]]*v["weight"] for v in m["weights"])))
        writer.writerow([format(t, ".17g"), *(format(v, ".17g") for v in values)])
    waveform = stream.getvalue().encode("utf-8")
    report = {"schema": 1, "case_id": case, "status": "pass",
              "scope": "native archived consecutive-beat check and instantaneous observation extraction; not literature acceptance",
              "manifest_sha256": sha256(raw),
              "input_sha256": {k: sha256(data(k)) for k in ROLES},
              "period_s": period, "phases": phases, "cycles": cycles,
              "independent_worst_scaled_error": worst,
              "phase_zero": "previous beat accepted endpoint",
              "observations": mapping,
              "waveform": {"file": "waveform.csv", "sha256": sha256(waveform),
                           "source": "fixed-site native periodic observation: "+case,
                           "time_column": "phase_s", "time_unit": "s", "phase_origin_s": 0}}
    return waveform, report


def publish(output, waveform, report):
    # Create a new bundle only after successful extraction. Never overwrite
    # existing source evidence or leave a partially written output bundle.
    if output.exists() or output.is_symlink():
        raise ValueError("output directory must not exist")
    stage = pathlib.Path(tempfile.mkdtemp(prefix=".waveform-", dir=output.parent))
    try:
        with (stage/"waveform.csv").open("wb") as stream:
            stream.write(waveform)
            stream.flush()
            os.fsync(stream.fileno())
        write_report(stage/"receipt.json", report)
        if output.exists() or output.is_symlink():
            raise ValueError("output directory already exists")
        stage.rename(output)
    finally:
        if stage.exists():
            shutil.rmtree(stage)


def self_test():
    with tempfile.TemporaryDirectory() as tmp:
        root = pathlib.Path(tmp)
        s = {"schema": 1, "case_id": "manufactured-not-literature",
             "inputs": {}, "observations": [
                 {"name":"p", "kind":"pressure", "domain":1, "object":"artery", "site":"midpoint", "x_m":.5},
                 {"name":"q", "kind":"flow", "domain":1, "object":"artery", "site":"midpoint", "x_m":.5},
                 {"name":"node_p", "kind":"pressure", "domain":0, "object":"heart", "site":"chamber"}]}
        def bind(role, text):
            path = root/(role+".raw")
            path.write_bytes(text.encode("utf-8"))
            s["inputs"][role] = {"file":path.name, "sha256":sha256(path.read_bytes())}
        bind("complete", json.dumps({"status":"completed","mode":"periodic","converged":True}))
        meta = {"converged":True,"previous_available":True,"cycles":3,
                "stable_cycles":2,"required_stable_cycles":2,"period_s":1.,
                "phases":2,"relative":0.,"worst_scaled_error":.5}
        bind("periodic", json.dumps(meta))
        bind("channels", "channel,kind,abs_tol,junction\n"
             "p0,pressure_pa,2,\np1,pressure_pa,2,\nq0,flow_m3_s,2,\nq1,flow_m3_s,2,\n"
             "heart,pressure_pa,2,\nmean,interface_inward_flow_m3_s,2,j\n")
        bind("labels", "channel,domain,object,cell,x_m\n"
             "p0,1,artery,0,0.25\np1,1,artery,1,0.75\nq0,1,artery,0,0.25\nq1,1,artery,1,0.75\n"
             "heart,0,heart,,\nmean,1,j / port 0,,\n")
        header = "phase_s,p0,p1,q0,q1,heart,mean\n"
        prev = header+"0.5,10,20,1,3,5,100\n1,12,22,2,4,6,200\n"
        last = header+"0.5,11,21,2,4,6,101\n1,13,23,3,5,7,201\n"
        bind("previous", prev)
        bind("last", last)
        manifest = root/"mapping.json"
        def run():
            manifest.write_text(json.dumps(s), encoding="utf-8")
            return export(manifest)
        def rejects():
            try:
                run()
            except ValueError:
                return
            raise AssertionError("invalid periodic evidence accepted")
        wave, receipt = run()
        assert wave.decode().splitlines() == ["phase_s,p,q,node_p","0,17,3,6","0.5,16,3,6","1,18,4,7"]
        assert receipt["independent_worst_scaled_error"] == .5
        assert receipt["waveform"]["sha256"] == sha256(wave)
        publish(root/"bundle", wave, receipt)
        assert (root/"bundle"/"waveform.csv").read_bytes() == wave
        try:
            publish(root/"bundle", wave, receipt)
        except ValueError:
            pass
        else:
            raise AssertionError("existing bundle replaced")
        s["observations"][0]["x_m"] = .1
        rejects()
        s["observations"][0]["x_m"] = .5
        old = s["observations"][1]
        s["observations"][1] = {"name":"q","kind":"flow","domain":1,"object":"j / port 0","site":"port"}
        rejects()
        s["observations"][1] = old
        bind("last", last.replace("0.5,", "0.4,", 1))
        rejects()
        bind("last", last.replace("11,21", "99,21"))
        rejects()
        bind("last", last)
        meta["converged"] = False
        bind("periodic", json.dumps(meta))
        rejects()
        meta["converged"] = True
        bind("periodic", json.dumps(meta))
        (root/"previous.raw").write_text("corrupted", encoding="utf-8")
        rejects()
        bind("previous", prev)
        assert run()[0] == wave
        print("periodic waveform extraction, true phase zero, physical mapping and evidence faults passed")


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        self_test()
    elif len(sys.argv) == 3:
        waveform, report = export(pathlib.Path(sys.argv[1]))
        publish(pathlib.Path(sys.argv[2]), waveform, report)
        print(json.dumps(report, indent=2, sort_keys=True, allow_nan=False))
    else:
        raise SystemExit("usage: export_periodic_waveforms.py mapping.json new-output-directory")
