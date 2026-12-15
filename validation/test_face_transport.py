import math
import unittest

from face_transport import audit, transport, HEADER, SIDES


class FaceTransport(unittest.TestCase):
    def test_unequal_windows(self):
        x = transport([.25, .5, .25], [-4., 1., 0.])
        self.assertEqual(x, dict(net_m3=-.5, forward_m3=.5, reverse_m3=1.,
                                 reverse_from_mean_m3=.5, hidden_reverse_m3=.5, reverse_duration_s=.25))
        for dt,q in [([0],[1]), ([1],[math.nan]), ([1],[])]:
            with self.assertRaises(ValueError):
                transport(dt,q)

    def test_complete_beat(self):
        layout = dict(vessels={1:{'tube':dict(sn=1,tn=2)}}, dom={1:dict(ports=[1])})
        states = [dict(phase=0,window=0,t_s=0.)]
        lines = [','.join(HEADER)]
        blocks = []

        def budgets(scale):
            terms = {end+key:scale*value for end in ('inlet','outlet')
                     for key,value in [('_m3',0.),('_reverse_m3',1.)]}
            return {s:{'tube':dict(sums=terms)} for s in SIDES}

        for p in range(1,41):
            blocks.append(dict(phase=p,windows=2,vessels=budgets(1)))
            for w in (1,2):
                k = len(states)
                t = k*.01
                dt = t-states[-1]['t_s']
                states.append(dict(phase=p,window=w,t_s=t))
                for s,sign in zip(SIDES,(1,-1)):
                    q = sign*(2*w-3)/dt
                    for end,node,external in [('in',1,1), ('out',2,0)]:
                        lines.append(f'{k},{s},1,tube,{end},{node},{external},1,1,{q}')
        replay = dict(windows=80,phases=blocks,vessel_budgets=budgets(40))

        def check(records):
            return audit(states,'\n'.join(records).encode(),layout,replay,False)

        # The two sides have identical phase means but opposite flow at every window.
        x = check(lines)['totals']['tube/in']
        self.assertEqual(x['full']['net_m3'], 0)
        self.assertEqual(x['full']['hidden_reverse_m3'], 40)
        self.assertEqual(x['absolute_flow_difference_m3'], 160)
        for bad in (lines[:-1], lines+[lines[-1]], lines[:2]+[lines[1]]+lines[3:]):
            with self.assertRaises(ValueError):
                check(bad)
        blocks[1]['vessels']['reduced']['tube']['sums']['outlet_reverse_m3'] = .5
        with self.assertRaisesRegex(ValueError, 'transport mismatch'):
            check(lines)


if __name__=='__main__':
    unittest.main()
