"""Accepted 1D storage and external pressure work for the VAL-10c3b fixture."""
import math
import pathlib
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'tools'))
from fv_energy_math import gradient


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def components(a, q, ref, beta, offset, rho, vein):
    """Kinetic and integrated wall energy per length, with U(ref)=0."""
    require(a > 0 and math.isfinite(a) and math.isfinite(q), 'invalid vessel state')
    r = a / ref
    # Factor the arterial potential to retain precision near reference area.
    root = math.sqrt(r)
    z = math.log(r)
    wall = (math.expm1(11*z)/11 + 2*math.expm1(-.5*z) if vein
            else (root-1)**2 * (2*root+1)/3)
    return rho*q*q/(2*a), offset*(a-ref) + beta*ref*wall


class Storage:
    """One trajectory. The pressure-work remainder includes unresolved FV terms."""
    def __init__(self, layout, initial):
        self.cells = []
        self.ports = {i: layout['ports'][i] for i in layout['vessels']}
        self.totals = {}
        self.start = {}
        self.previous = {}
        self.windows = 0
        self.max_error = 0.
        self.work = dict.fromkeys(self.ports, 0.)
        self.remainder_l1 = dict.fromkeys(self.ports, 0.)
        for i, vessels in layout['vessels'].items():
            blood = layout['dom'][i]['config']['blood']
            require(blood['rho'] == 1060 and blood['sigma'] == .5, 'unexpected blood model')
            for name, v in vessels.items():
                vein = name in ('vein1', 'vein2', 'pulmVein')
                require(v.get('vesselType', 'artery') == ('vein' if vein else 'artery'),
                        'unexpected wall law')
                require(set(v) <= {'label','sn','tn','L','M','R0','E','h0','Pd','inlet',
                                   'outletType','Pinit','vesselType'}, 'unsupported vessel modifier')
                radius = v['R0']
                require(all(math.isfinite(v[k]) and v[k] > 0 for k in ('L','R0','h0','E'))
                        and math.isfinite(v['Pd']), 'invalid vessel coefficients')
                h = v['h0']/radius
                beta = v['E'] * (h**3/9 if vein else h/.75)
                coeff = (math.pi*radius**2, beta, v['Pd'], blood['rho'], vein)
                dx = v['L']/v['M']
                self.totals[name] = dict(kinetic_delta_j=0., wall_delta_j=0.)
                for k in range(v['M']):
                    key = f'd{i}/{name}/{k}/'
                    state = initial[key+'a'], initial[key+'q']
                    self.cells.append((i, name, key, dx, coeff))
                    self.previous[key] = state
                    self.start[key] = components(*state, *coeff)
        require(len(self.cells) == 29 and len(self.totals) == 7, 'incomplete vessel storage')

    def update(self, current, dt, work):
        require(dt > 0 and math.isfinite(dt), 'invalid storage clock')
        changes = {i: [] for i in self.ports}
        for i, name, key, dx, coeff in self.cells:
            a, q = self.previous[key]
            b, p = current[key+'a'], current[key+'q']
            require(abs(q)*dt <= a*dx, 'cell advection exceeds one cell per step')
            e0 = components(a, q, *coeff)
            e1 = components(b, p, *coeff)
            dk, du = (dx*(y-x) for x, y in zip(e0, e1))
            ga, gq = gradient(a, q, b, p, *coeff)
            contraction = dx*(ga*(b-a) + gq*(p-q))
            err = abs(dk+du-contraction)
            require(math.isfinite(err), 'nonfinite vessel contraction')
            self.max_error = max(self.max_error, err)
            self.totals[name]['kinetic_delta_j'] += dk
            self.totals[name]['wall_delta_j'] += du
            changes[i].append(contraction)
            self.previous[key] = b, p
        for i, ports in self.ports.items():
            w = math.fsum(work[k] for k in ports)
            require(math.isfinite(w), 'nonfinite native pressure work')
            self.work[i] += w
            self.remainder_l1[i] += abs(math.fsum(changes[i])-w)
        self.windows += 1

    def report(self, expected_count, tolerance):
        require(self.windows == expected_count > 0, 'vessel window coverage')
        endpoints = {name: [0., 0.] for name in self.totals}
        for _, name, key, dx, coeff in self.cells:
            end = components(*self.previous[key], *coeff)
            for j in (0, 1):
                endpoints[name][j] += dx*(end[j]-self.start[key][j])
        for name, values in endpoints.items():
            for j, term in enumerate(('kinetic_delta_j', 'wall_delta_j')):
                require(abs(values[j]-self.totals[name][term]) <= tolerance, 'vessel storage telescoping')
        delta = math.fsum(x for pair in endpoints.values() for x in pair)
        w = math.fsum(self.work.values())
        return dict(windows=self.windows, cells=len(self.cells), vessels=self.totals,
                    storage_delta_j=delta, external_pressure_work_j=w,
                    storage_minus_pressure_work_j=delta-w,
                    domain_window_remainder_l1_j=math.fsum(self.remainder_l1.values()),
                    max_cell_gradient_error_j=self.max_error)
