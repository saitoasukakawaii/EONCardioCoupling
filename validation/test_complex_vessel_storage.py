"""Analytic controls for the 29-cell accepted-state observer."""
import math
import unittest
from complex_vessel_storage import Storage, components
from audit_complex_periodic import CELLS


def fixture():
    layout = dict(ports={}, vessels={}, dom={})
    state = {}
    for name in CELLS:
        i = dict(aorta=5, artery1=5, artery2=5, pulmArtery=6, pulmVein=7, vein1=8, vein2=9)[name]
        vein = name in ('vein1','vein2','pulmVein')
        layout['dom'][i] = {'config': {'blood': {'rho':1060., 'sigma':.5}}}
        layout['ports'].setdefault(i, []).append(name)
        layout['vessels'].setdefault(i, {})[name] = dict(R0=.003, E=700000., h0=.0003, Pd=0.,
                                           L=.1, M=CELLS[name], vesselType='vein' if vein else 'artery')
        for k in range(CELLS[name]):
            key = f'd{i}/{name}/{k}/'
            state[key+'a'] = math.pi*.003**2
            state[key+'q'] = 0.
    return layout, state, dict.fromkeys(CELLS, 0.)


class TestStorage(unittest.TestCase):
    def test_primitive(self):
        for vein in (False, True):
            for r in (.75, 1., 1.2):
                k, u = components(2*r, -3., 2., 5., 7., 4., vein)
                self.assertAlmostEqual(k, 9/r)
                integral = ((r**11-1)/11+2*(r**(-.5)-1) if vein else
                            2*(r**1.5-1)/3-(r-1))
                self.assertAlmostEqual(u, 14*(r-1)+10*integral)

    def test_transport_and_return(self):
        layout, state, work = fixture()
        obs = Storage(layout, state)
        new = {k:(-1.e-6 if k.endswith('/q') else v*1.02) for k,v in state.items()}
        work['aorta'] = -1.e-6
        obs.update(new, .0001, work)
        r = obs.report(1, 1.e-12)
        self.assertAlmostEqual(r['vessels']['aorta']['kinetic_delta_j'],
                               .1*1060*1.e-12/(2*math.pi*.003**2*1.02), places=15)
        u = (1.02**11-1)/11+2*(1.02**(-.5)-1)
        self.assertAlmostEqual(r['vessels']['vein2']['wall_delta_j'],
                               .1*math.pi*.003**2*700000*.1**3/9*u, places=15)
        self.assertLess(r['max_cell_gradient_error_j'], 1.e-12)
        obs.update(state, .0001, work)
        r = obs.report(2, 1.e-12)
        self.assertEqual(r['storage_delta_j'], 0.)
        self.assertEqual(r['storage_minus_pressure_work_j'], 2.e-6)
        self.assertGreater(r['domain_window_remainder_l1_j'], 2.e-6)

    def test_refusals(self):
        layout, state, work = fixture()
        obs = Storage(layout, state)
        with self.assertRaises(ValueError):
            obs.report(1, 1.e-12)
        for key, value in [('a',0.), ('q',math.nan), ('q',1.)]:
            bad = dict(state)
            bad['d5/aorta/0/'+key] = value
            with self.assertRaises(ValueError):
                Storage(layout, bad).update(state, .0001, work)
        layout['vessels'][5]['aorta']['K'] = 3.
        with self.assertRaises(ValueError):
            Storage(layout, state)


if __name__ == '__main__':
    unittest.main()
