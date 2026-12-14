#!/usr/bin/env python3
"""Independent geometry/kinematics audit of raw single-rank conformal BE checkpoints."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import unittest

from verify_fsi_external_ledger import audit as audit_ledger

SOURCES = ("native", "external")
PORTS = (1, 7)
STEPS = (1, 2)
DTS = (0.004, 0.003)
FIELD_NAMES = ("ux", "uy", "uz", "p", "dmx", "dmy", "dmz",
               "vsx", "vsy", "vsz", "dsx", "dsy", "dsz")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path, header):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        require(tuple(reader.fieldnames or ()) == header, f"invalid header: {path.name}")
        result = list(reader)
    require(result and all(None not in r and all(v is not None for v in r.values())
                           for r in result), f"missing or malformed rows: {path.name}")
    return result


def values(row, keys):
    result = tuple(float(row[k]) for k in keys)
    require(all(map(math.isfinite, result)), "nonfinite field or coordinate")
    return result


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def mul(a, s):
    return tuple(x * s for x in a)


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def length(a):
    return math.hypot(*a)


def determinant(x):
    a, b, c, d = x
    return dot(sub(b, a), cross(sub(c, a), sub(d, a)))


def tet_volume_ratio(reference, current):
    d0, d1 = determinant(reference), determinant(current)
    require(math.isfinite(d0) and math.isfinite(d1) and d0 != 0.0,
            "degenerate reference or nonfinite Tet4")
    ratio = d1/d0
    require(math.isfinite(ratio) and ratio > 0.0, "inverted or collapsed endpoint Tet4")
    return abs(d1)/6.0, ratio


def face_area_flux(x, opposite, velocities):
    a, b, c = x
    av = mul(cross(sub(b, a), sub(c, a)), 0.5)
    side = dot(av, sub(opposite, a))
    require(length(av) > 0.0 and side != 0.0 and math.isfinite(side),
            "degenerate pressure triangle")
    if side > 0.0:
        av = mul(av, -1.0)
    mean = tuple(math.fsum(v[k] for v in velocities)/3.0 for k in range(3))
    q = dot(av, mean)
    require(math.isfinite(q), "nonfinite reconstructed port flux")
    return length(av), q


def check_close(a, b, message, atol=1e-12, rtol=1e-10):
    require(math.isfinite(a) and math.isfinite(b) and
            math.isclose(a, b, rel_tol=rtol, abs_tol=atol), message)
    return abs(a-b)


def kinematic_errors(previous, current, dt, interface, solid_nodes):
    be, alias_u, alias_d = 0.0, 0.0, 0.0
    for i in solid_nodes:
        old, new = previous[i], current[i]
        expected = add(old[10:13], mul(new[7:10], dt))
        for k in range(3):
            be = max(be, check_close(new[10+k], expected[k], "solid BE displacement increment", 1e-12))
        if i in interface:
            for k in range(3):
                alias_u = max(alias_u, check_close(new[k], new[7+k], "shared interface velocity"))
                alias_d = max(alias_d, check_close(new[4+k], new[10+k], "shared interface displacement"))
                check_close(new[4+k], old[4+k]+dt*new[k], "interface mesh BE displacement")
    return be, alias_u, alias_d


def load_mesh(root):
    nodes, cells, faces = {}, {}, {}
    for r in rows(root/"external_nodes.csv", ("node", "x", "y", "z")):
        i = int(r["node"])
        require(i >= 0 and i not in nodes, "duplicate or invalid node")
        nodes[i] = values(r, ("x", "y", "z"))
    require(set(nodes) == set(range(len(nodes))), "missing partition node")
    for name, table, n, tags in (("cells", cells, 4, (10, 20)), ("faces", faces, 3, None)):
        kind = "cell" if name == "cells" else "face"
        indices = tuple(f"n{k}" for k in range(n))
        for r in rows(root/f"external_{name}.csv", (kind, "tag") + indices):
            i, tag = int(r[kind]), int(r["tag"])
            conn = tuple(int(r[k]) for k in indices)
            require(i >= 0 and i not in table and (tags is None or tag in tags)
                    and len(set(conn)) == n and all(k in nodes for k in conn),
                    "invalid or repeated topology")
            table[i] = (tag, conn)
        require(set(table) == set(range(len(table))), "incomplete partition topology")
    return nodes, cells, faces


def audit(root):
    ledger_report = audit_ledger(root/"external_ledger.csv")
    ledger = {}
    with (root/"external_ledger.csv").open(newline="", encoding="utf-8") as stream:
        for r in csv.DictReader(stream):
            ledger[r["source"], int(r["step"]), int(r["tag"])] = r
    nodes, cells, faces = load_mesh(root)
    fluid = [conn for tag, conn in cells.values() if tag == 10]
    solid = [conn for tag, conn in cells.values() if tag == 20]
    fluid_nodes = set().union(*map(set, fluid))
    solid_nodes = set().union(*map(set, solid))
    interface = fluid_nodes & solid_nodes
    require(fluid and solid and interface and fluid_nodes | solid_nodes == set(nodes),
            "missing fluid/solid domain or conformal interface")
    # Find the opposite vertex from Tet4 connectivity, independently of native face numbering.
    owners = {}
    for tet in fluid:
        for k, opposite in enumerate(tet):
            key = tuple(sorted(tet[:k] + tet[k+1:]))
            owners.setdefault(key, []).append(opposite)
    port_faces = {tag: [] for tag in PORTS}
    seen = set()
    for tag, conn in faces.values():
        if tag not in PORTS:
            continue
        key = tuple(sorted(conn))
        require(key not in seen and len(owners.get(key, ())) == 1 and not set(conn)&interface,
                "port is not a unique non-interface fluid boundary triangle")
        seen.add(key)
        port_faces[tag].append((conn, owners[key][0]))
    require(all(port_faces.values()), "missing pressure port faces")

    fields = {}
    for r in rows(root/"external_fields.csv", ("source", "step", "node") + FIELD_NAMES):
        source, step, i = r["source"], int(r["step"]), int(r["node"])
        key = source, step, i
        require(source in SOURCES and step in STEPS and i in nodes and key not in fields,
                "unexpected or duplicate accepted field")
        fields[key] = values(r, FIELD_NAMES)
    require(len(fields) == len(SOURCES)*len(STEPS)*len(nodes), "incomplete accepted field snapshot")

    maxima = dict(fluid_inventory_m3=0., port_area_m2=0., port_flux_m3_s=0.,
                  port_work_j=0., solid_be_displacement_m=0., interface_velocity_m_s=0.,
                  interface_displacement_m=0., native_external_field_abs=0.)
    min_j = {"fluid": math.inf, "solid": math.inf}
    reference_volume = math.fsum(tet_volume_ratio([nodes[i] for i in tet],
                                                [nodes[i] for i in tet])[0] for tet in fluid)
    for source in SOURCES:
        previous = {i: (0.0,)*len(FIELD_NAMES) for i in nodes}
        before = reference_volume
        for step, dt in zip(STEPS, DTS):
            current = {i: fields[source, step, i] for i in nodes}
            xyz = {i: add(nodes[i], current[i][4:7]) for i in fluid_nodes}
            wall = {i: add(nodes[i], current[i][10:13]) for i in solid_nodes}
            volume = []
            for name, domain, position in (("fluid", fluid, xyz), ("solid", solid, wall)):
                for tet in domain:
                    v, j = tet_volume_ratio([nodes[i] for i in tet], [position[i] for i in tet])
                    min_j[name] = min(min_j[name], j)
                    if name == "fluid":
                        volume.append(v)
            after = math.fsum(volume)
            be, u, d = kinematic_errors(previous, current, dt, interface, solid_nodes)
            for key, error in (("solid_be_displacement_m", be), ("interface_velocity_m_s", u),
                               ("interface_displacement_m", d)):
                maxima[key] = max(maxima[key], error)
            for tag in PORTS:
                areas, fluxes = [], []
                for conn, opposite in port_faces[tag]:
                    for i in conn:
                        require(all(x == 0.0 for x in current[i][4:7]+previous[i][4:7]),
                                "fixed pressure port moved")
                    area, flux = face_area_flux([xyz[i] for i in conn], xyz[opposite],
                                                [current[i][:3] for i in conn])
                    areas.append(area)
                    fluxes.append(flux)
                r = ledger[source, step, tag]
                for metric, actual, expected in (
                    ("fluid_inventory_m3", before, float(r["volume_before_m3"])),
                    ("fluid_inventory_m3", after, float(r["volume_after_m3"])),
                    ("port_area_m2", math.fsum(areas), float(r["area_m2"])),
                    ("port_flux_m3_s", math.fsum(fluxes), float(r["outward_q_m3_s"])),
                    ("port_work_j", float(r["pressure_pa"])*dt*math.fsum(fluxes), float(r["outward_work_j"]))):
                    maxima[metric] = max(maxima[metric], check_close(actual, expected, metric+" mismatch"))
            before, previous = after, current
    for step in STEPS:
        for i in nodes:
            for a, b in zip(fields["native", step, i], fields["external", step, i]):
                maxima["native_external_field_abs"] = max(maxima["native_external_field_abs"],
                                                          check_close(a, b, "native/external raw field parity"))
    names = ("external_nodes.csv", "external_cells.csv", "external_faces.csv",
             "external_fields.csv", "external_ledger.csv")
    return {"status": "pass", "scope": "pinned conformal single-rank fixed-port BE geometry and kinematics",
            "nodes": len(nodes), "fluid_tets": len(fluid), "solid_tets": len(solid),
            "interface_nodes": len(interface), "min_endpoint_j": min_j, "maxima": maxima,
            "ledger_status": ledger_report["status"],
            "sha256": {name: hashlib.sha256((root/name).read_bytes()).hexdigest() for name in names}}


class GeometryTests(unittest.TestCase):
    def test_volume_and_orientation(self):
        x = [(0.,0.,0.), (1.,0.,0.), (0.,1.,0.), (0.,0.,1.)]
        self.assertEqual(tet_volume_ratio(x, x), (1./6., 1.))
        self.assertEqual(tet_volume_ratio(x, [mul(p, 2.) for p in x]), (8./6., 8.))
        with self.assertRaisesRegex(ValueError, "inverted"):
            tet_volume_ratio(x, [x[1], x[0], x[2], x[3]])
        with self.assertRaises(ValueError):
            tet_volume_ratio(x, [x[0]]*4)

    def test_face_orientation_and_linear_flux(self):
        x = [(0.,0.,0.), (1.,0.,0.), (0.,1.,0.)]
        v = [(0.,0.,1.), (0.,0.,2.), (0.,0.,3.)]
        self.assertEqual(face_area_flux(x, (0.,0.,1.), v), (0.5, -1.))
        self.assertEqual(face_area_flux(x[::-1], (0.,0.,1.), v[::-1]), (0.5, -1.))
        with self.assertRaises(ValueError):
            face_area_flux([x[0]]*3, (0.,0.,1.), v)

    def test_interface_and_be(self):
        old = {0: (0.,)*13}
        valid = (2.,0.,0.,0.,0.2,0.,0.,2.,0.,0.,0.2,0.,0.)
        self.assertEqual(kinematic_errors(old, {0: valid}, 0.1, {0}, {0}), (0.,0.,0.))
        for index, bad in ((0, 3.), (4, 0.3), (10, 0.3)):
            new = list(valid)
            new[index] = bad
            with self.assertRaises(ValueError):
                kinematic_errors(old, {0: new}, 0.1, {0}, {0})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    require(args.report.resolve() not in {(args.root/name).resolve() for name in
            ("external_nodes.csv", "external_cells.csv", "external_faces.csv",
             "external_fields.csv", "external_ledger.csv")}, "report must not overwrite raw evidence")
    result = audit(args.root)
    args.report.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        unittest.main(argv=[sys.argv[0]])
    else:
        main()
