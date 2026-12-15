"""Check errors inside a phase, including differences that cancel on averaging."""
import math
import unittest

from audit_complex_periodic import REL
from complex_pair import PairComparison, compare_records

LAYOUT = dict(groups={'p':['q1','q2']}, ports={0:['q1'],1:['q2']},
              incidence={'q1':'p','q2':'p'}, states={'a'},
              tol={'p':1.,'a':1.,'q1':1.,'q2':1.})


def step(pair, index=(1,1), t0=0., t1=1., a=0., p=0., v=0.):
    pair.add(index,t0,t1,[{'a':0.},{'a':a}],
             [{'q1':0.,'q2':0.},{'q1':p,'q2':p}],
             [{'q1':0.,'q2':0.},{'q1':v,'q2':-v}])


class Tests(unittest.TestCase):
    def test_flow_cancellation(self):
        # Equal and opposite errors on consecutive half-intervals disappear
        # in the phase average. Refuse the first one, even with exact mass.
        for v in (.75,-.75):
            with self.assertRaisesRegex(ValueError, 'window 1.*q1'):
                step(PairComparison(LAYOUT,0.),t1=.5,v=v)

    def test_intermediate_state_and_pressure(self):
        for key,channel in [('a','a'),('p','p')]:
            pair = PairComparison(LAYOUT,0.)
            step(pair)
            with self.assertRaisesRegex(ValueError, 'window 2.*'+channel+', full'):
                step(pair,(1,2),1.,2.,**{key:2.})

    def test_time_weight_and_phase_reset(self):
        pair = PairComparison(LAYOUT,0.)
        step(pair,t1=.25,a=.5,v=.125)
        step(pair,(1,2),.25,.75,v=-.125)
        step(pair,(2,1),.75,1.)
        report = pair.report(3,2,1.)
        self.assertEqual(report['comparisons'],12)
        self.assertEqual(report['worst']['window'],1)
        self.assertEqual([x['phase'] for x in report['phase_peaks']],[1,2])
        self.assertAlmostEqual(report['time_weighted_scaled_rms']['state'],.25/(1.+REL*.5))
        self.assertEqual(report['cumulative_absolute_port_volume_difference_m3']['q1'],.25)
        for args in ((4,2,1.),(3,1,1.),(3,2,2.)):
            with self.assertRaises(ValueError):
                pair.report(*args)

    def test_refusals(self):
        for options in (dict(index=(1,2)),dict(index=(2,1)),dict(t1=0.),
                        dict(t0=.1),dict(a=math.nan),dict(v=math.inf)):
            with self.assertRaises(ValueError):
                step(PairComparison(LAYOUT,0.),**options)
        with self.assertRaisesRegex(ValueError,'unshared'):
            PairComparison(LAYOUT,0.).add((1,1),0.,1.,[{'a':0.}]*2,
                [{'q1':1.,'q2':0.}]*2,[{'q1':0.,'q2':0.}]*2)

    def test_global_port_index(self):
        states = [((0,0),0.,None),((1,1),1.,[{'a':0.}]*2),((2,1),2.,[{'a':0.}]*2)]
        ports = {(k,s,i,0):dict(p=0.,v=0.) for k in (1,2) for s in ('full','reduced') for i in (0,1)}
        ports[2,'reduced',0,0]['v'] = .75
        r = compare_records(LAYOUT,states,ports,2)
        self.assertEqual((r['worst']['channel'],r['worst']['phase']),('q1',2))
        del ports[1,'full',1,0]
        with self.assertRaises(ValueError):
            compare_records(LAYOUT,states,ports,2)


if __name__=='__main__':
    unittest.main()
