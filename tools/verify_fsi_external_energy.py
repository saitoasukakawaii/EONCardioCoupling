#!/usr/bin/env python3
"""Independent tested-equation work balance for the pinned linear-solid BE fixture."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import unittest

from verify_fsi_external_geometry import (
    SOURCES, PORTS, STEPS, DTS, FIELD_NAMES, add, sub, mul, dot, cross,
    determinant, load_mesh, rows, values, require, audit as audit_geometry,
)

MATERIAL = ("fluid_density", "fluid_viscosity", "solid_density", "young",
            "poisson", "grad_div_viscosity", "fixed_tau")
ABS_J, REL = 1e-11, 1e-7
TERMS = ("fluid_kinetic_change", "solid_kinetic_change", "elastic_change",
         "fluid_be_increment", "solid_be_increment", "elastic_be_increment",
         "ale_mass_geometry", "relative_advection", "viscous",
         "grad_div", "supg", "pspg", "outward_pressure_work")


def geometry(x):
    a, b, c, d = x
    e1, e2, e3 = sub(b, a), sub(c, a), sub(d, a)
    det = determinant(x)
    require(math.isfinite(det) and det != 0.0, "invalid Tet4 energy geometry")
    g1, g2, g3 = (mul(v, 1.0/det) for v in
                  (cross(e2, e3), cross(e3, e1), cross(e1, e2)))
    g0 = tuple(-math.fsum(v[k] for v in (g1, g2, g3)) for k in range(3))
    return abs(det)/6.0, (g0, g1, g2, g3)


def gradient(field, grads):
    return tuple(tuple(math.fsum(field[a][i]*grads[a][j] for a in range(4))
                       for j in range(3)) for i in range(len(field[0])))


def matvec(a, x):
    return tuple(dot(row, x) for row in a)


def integral_product(volume, a, b):
    # Exact integral of two affine vector fields. Diagonal barycentric
    # moments are V/10, off-diagonal moments are V/20.
    return volume/20.0 * math.fsum((1 + int(i == j))*dot(a[i], b[j])
                                  for i in range(4) for j in range(4))


def kinetic(volume, density, u):
    return 0.5*density*integral_product(volume, u, u)


def strain_density(grad, young, poisson):
    mu = young/(2.0*(1.0+poisson))
    lam = young*poisson/((1.0+poisson)*(1.0-2.0*poisson))
    trace = math.fsum(grad[i][i] for i in range(3))
    eps2 = math.fsum((0.5*(grad[i][j]+grad[j][i]))**2
                     for i in range(3) for j in range(3))
    return mu*eps2 + 0.5*lam*trace*trace


def fluid_terms(reference, old, new, dt, mat):
    rho, mu, gd = (mat[k] for k in
                   ("fluid_density", "fluid_viscosity", "grad_div_viscosity"))
    old_x = [add(x, v[4:7]) for x, v in zip(reference, old)]
    new_x = [add(x, v[4:7]) for x, v in zip(reference, new)]
    v0, _ = geometry(old_x)
    v1, grads = geometry(new_x)
    vr, _ = geometry(reference)
    old_u, u = [v[:3] for v in old], [v[:3] for v in new]
    du = [sub(a, b) for a, b in zip(u, old_u)]
    w = [mul(sub(a[4:7], b[4:7]), 1.0/dt) for a, b in zip(new, old)]
    transport = [mul(sub(a, b), rho) for a, b in zip(u, w)]
    gu = gradient(u, grads)
    gp = gradient([(v[3],) for v in new], grads)[0]
    adv = [matvec(gu, v) for v in transport]
    strong = [add(add(mul(a, rho/dt), b), gp) for a, b in zip(du, adv)]
    tau = mat["fixed_tau"]
    if tau < 0.0:
        # Pinned native fixed-cell tau: predecessor speed on reference h.
        h = (6.0*vr)**(1.0/3.0)
        speed2 = math.fsum(dot(v, v) for v in old_u)/4.0
        tau = 1.0/math.sqrt(4*rho*rho/(dt*dt) + 4*rho*rho*speed2/(h*h)
                            + 16*mu*mu/(h**4))
    div = math.fsum(gu[i][i] for i in range(3))
    eps2 = math.fsum((0.5*(gu[i][j]+gu[j][i]))**2
                     for i in range(3) for j in range(3))
    return {
        "fluid_kinetic_change": kinetic(v1, rho, u)-kinetic(v0, rho, old_u),
        "fluid_be_increment": kinetic(v1, rho, du),
        "ale_mass_geometry": kinetic(v0, rho, old_u)-kinetic(v1, rho, old_u),
        "relative_advection": dt*integral_product(v1, u, adv),
        "viscous": dt*v1*2.0*mu*eps2,
        "grad_div": dt*v1*gd*div*div,
        "supg": dt*tau*integral_product(v1, adv, strong),
        "pspg": dt*tau*integral_product(v1, [gp]*4, strong),
    }


def solid_terms(reference, old, new, mat):
    v, grads = geometry(reference)
    rho, young, poisson = (mat[k] for k in ("solid_density", "young", "poisson"))
    u0, u1 = [x[7:10] for x in old], [x[7:10] for x in new]
    d0, d1 = [x[10:13] for x in old], [x[10:13] for x in new]
    du = [sub(a, b) for a, b in zip(u1, u0)]
    dd = [sub(a, b) for a, b in zip(d1, d0)]
    e0, e1, de = (v*strain_density(gradient(x, grads), young, poisson)
                  for x in (d0, d1, dd))
    return {"solid_kinetic_change": kinetic(v, rho, u1)-kinetic(v, rho, u0),
            "solid_be_increment": kinetic(v, rho, du),
            "elastic_change": e1-e0, "elastic_be_increment": de}


def balance(terms):
    require(set(terms) == set(TERMS) and all(map(math.isfinite, terms.values())),
            "nonfinite or incomplete energy terms")
    for k in ("fluid_be_increment", "solid_be_increment", "elastic_be_increment", "viscous", "grad_div"):
        require(terms[k] >= 0.0, f"negative nonnegative term {k}")
    defect = math.fsum(terms.values())
    scale = math.fsum(abs(x) for x in terms.values())
    limit = ABS_J + REL*scale
    require(math.isfinite(defect) and math.isfinite(limit) and abs(defect) <= limit,
            f"discrete mechanical work imbalance {defect:.17g} J, limit {limit:.17g}")
    return {"terms_j": terms, "signed_closure_j": defect, "limit_j": limit}


def audit(root):
    geom = audit_geometry(root)
    material_rows = rows(root/"external_material.csv", MATERIAL)
    require(len(material_rows) == 1, "material receipt shape")
    mat = dict(zip(MATERIAL, values(material_rows[0], MATERIAL)))
    require(all(mat[k] > 0.0 for k in ("fluid_density", "fluid_viscosity", "solid_density", "young"))
            and -1.0 < mat["poisson"] < 0.5 and mat["grad_div_viscosity"] >= 0.0
            and (mat["fixed_tau"] == -1.0 or mat["fixed_tau"] >= 0.0),
            "unsupported material or stabilization")
    nodes, cells, _ = load_mesh(root)
    fields = {}
    for r in rows(root/"external_fields.csv", ("source", "step", "node")+FIELD_NAMES):
        key = r["source"], int(r["step"]), int(r["node"])
        require(key not in fields, "duplicate field")
        fields[key] = values(r, FIELD_NAMES)
    work = {}
    with (root/"external_ledger.csv").open(newline="", encoding="utf-8") as stream:
        for r in csv.DictReader(stream):
            work[r["source"], int(r["step"]), int(r["tag"])] = float(r["outward_work_j"])
    result = {}
    for source in SOURCES:
        previous = {i: (0.0,)*len(FIELD_NAMES) for i in nodes}
        for step, dt in zip(STEPS, DTS):
            current = {i: fields[source, step, i] for i in nodes}
            terms = {k: [] for k in TERMS}
            for tag, conn in cells.values():
                x, old, new = [nodes[i] for i in conn], [previous[i] for i in conn], [current[i] for i in conn]
                require(tag in (10, 20), "unsupported cell region")
                local = fluid_terms(x, old, new, dt, mat) if tag == 10 else solid_terms(x, old, new, mat)
                for k, v in local.items():
                    terms[k].append(v)
            terms["outward_pressure_work"].extend(work[source, step, tag] for tag in PORTS)
            result[source, step] = balance({k: math.fsum(v) for k, v in terms.items()})
            previous = current
    parity = {}
    for step in STEPS:
        a, b = (result[source, step]["terms_j"] for source in SOURCES)
        for k in TERMS:
            require(math.isclose(a[k], b[k], abs_tol=1e-12, rel_tol=1e-9),
                    f"native/external energy term mismatch: {step}/{k}")
            parity[k] = max(parity.get(k, 0.0), abs(a[k]-b[k]))
    return {"status": "pass", "scope": "linear-solid conformal fixed-port BE discrete tested-equation work; not a continuum energy inequality",
            "material": mat, "geometry_status": geom["status"],
            "windows": [{"source": s, "step": k, **result[s, k]} for s in SOURCES for k in STEPS],
            "max_native_external_term_difference_j": parity,
            "sha256": {**geom["sha256"], "external_material.csv": hashlib.sha256((root/"external_material.csv").read_bytes()).hexdigest()}}


class EnergyTests(unittest.TestCase):
    x = [(0.,0.,0.), (1.,0.,0.), (0.,1.,0.), (0.,0.,1.)]
    mat = dict(zip(MATERIAL, (1., 1., 2., 100., .3, 0., .1)))

    def test_gradient_mass(self):
        v, g = geometry(self.x)
        self.assertEqual(gradient(self.x, g), ((1.,0.,0.), (0.,1.,0.), (0.,0.,1.)))
        self.assertAlmostEqual(integral_product(v, [(2.,0.,0.)]*4, [(3.,0.,0.)]*4), 1.0)
        a = [(1.,0.,0.), (0.,0.,0.), (0.,0.,0.), (0.,0.,0.)]
        self.assertAlmostEqual(integral_product(v, a, a), 1./60.)

    def test_fluid_inertia_and_pressure(self):
        old = [(0.,)*13]*4
        new = [(2.,0.,0.)+(0.,)*10]*4
        t = fluid_terms(self.x, old, new, .1, self.mat)
        self.assertAlmostEqual(t["fluid_kinetic_change"], 1./3.)
        self.assertAlmostEqual(t["fluid_be_increment"], 1./3.)
        self.assertAlmostEqual(t["viscous"], 0.)
        # Zero velocity and affine pressure: PSPG work is tau*dt*V*|grad p|².
        pressure = [(0.,0.,0.,x[0])+(0.,)*9 for x in self.x]
        t = fluid_terms(self.x, old, pressure, .1, self.mat)
        self.assertAlmostEqual(t["pspg"], .1*.1/6.)
        self.assertEqual(t["supg"], 0.)

    def test_solid_be_identity(self):
        old = [(0.,)*13]*4
        new = [(0.,)*7+mul(x, 2.)+mul(x, .2) for x in self.x]
        t = solid_terms(self.x, old, new, self.mat)
        self.assertAlmostEqual(t["solid_kinetic_change"], t["solid_be_increment"])
        self.assertAlmostEqual(t["elastic_change"], t["elastic_be_increment"])
        self.assertGreater(t["elastic_change"], 0.)

    def test_ale_geometry_and_gate(self):
        old = [(1.,0.,0.)+(0.,)*10]*4
        new = [v[:4]+x+v[7:] for v, x in zip(old, self.x)]
        t = fluid_terms(self.x, old, new, .1, self.mat)
        self.assertAlmostEqual(t["fluid_kinetic_change"]+t["ale_mass_geometry"], 0.)
        self.assertEqual(t["fluid_be_increment"], 0.)
        terms = dict.fromkeys(TERMS, 0.)
        terms.update(viscous=2., outward_pressure_work=-2.)
        self.assertEqual(balance(terms)["signed_closure_j"], 0.)
        terms["outward_pressure_work"] = -1.9
        with self.assertRaisesRegex(ValueError, "imbalance"):
            balance(terms)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("report", type=Path)
    args = parser.parse_args()
    require(args.report.resolve() not in {p.resolve() for p in args.root.glob("external_*.csv")},
            "report must not overwrite raw evidence")
    report = audit(args.root)
    args.report.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[1:] == ["--self-test"]:
        unittest.main(argv=[sys.argv[0]])
    else:
        main()
