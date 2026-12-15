"""Cancellation, reversal and aggregation controls for individual vessel ledgers."""
import unittest

import complex_vessel_balance as b


def row(k, a, z, inlet, outlet):
    key = (k,'full',5,'aorta')
    v = dict(L=1.,M=1)
    faces = {key+('in',):dict(q=inlet),key+('out',):dict(q=outlet)}
    return b.window(key,v,faces,{'d5/aorta/0/a':a},{'d5/aorta/0/a':z},
                    1.,dict(residual_j=0.),1,k)


class TestBalance(unittest.TestCase):
    def test_reversal_and_partition(self):
        rows = [row(1,4.,5.,2.,1.),row(2,5.,4.,-2.,-1.),row(3,4.,4.,1.,1.)]
        all_steps = b.combine('aorta',rows,3)
        halves = [b.combine('aorta',rows[:2],2),b.combine('aorta',rows[2:],1)]
        self.assertEqual(all_steps,b.combine('aorta',halves,3))
        self.assertEqual(all_steps['sums']['inlet_reverse_m3'],2.)
        self.assertEqual(all_steps['sums']['outlet_reverse_m3'],1.)

    def test_compensating_volume_errors(self):
        for sign in (1,-1):
            with self.assertRaisesRegex(ValueError,'aorta: local volume'):
                row(1,1.,1.,sign*2*b.VOLUME,0.)

    def test_small_change_on_large_inventory(self):
        key = (1,'full',5,'aorta')
        faces = {key+('in',):dict(q=1.),key+('out',):dict(q=0.)}
        old = {'d5/aorta/0/a':1.e16,'d5/aorta/1/a':1.}
        new = dict(old,**{'d5/aorta/1/a':2.})
        # The rounded sums differ by two, but the area change is one.
        r = b.window(key,dict(L=2.,M=2),faces,old,new,1.,dict(residual_j=0.),1,1)
        self.assertEqual(r['peak']['absolute_m3'],0.)

    def test_cumulative_drift(self):
        rows = [row(i,1.,1.,.6*b.VOLUME,0.) for i in (1,2)]
        with self.assertRaisesRegex(ValueError,'cumulative'):
            b.combine('aorta',rows,2)

    def test_missing_or_discontinuous(self):
        first = row(1,1.,1.,0.,0.)
        with self.assertRaisesRegex(ValueError,'incomplete'):
            b.combine('aorta',[first],2)
        with self.assertRaisesRegex(ValueError,'discontinuous'):
            b.combine('aorta',[first,row(2,2.,2.,0.,0.)],2)

    def test_unsigned_correction(self):
        terms = dict.fromkeys(('friction_j','pressure_j','kinetic_j','flux_defect_j',
                               'source_difference_j','acceptance_correction_j',
                               'external_pressure_j','storage_j'),0.)
        # Opposite corrections cancel in the signed energy equation.
        budgets = {n:dict(sums=dict(terms,absolute_cell_correction_j=b.LIMITS['acceptance_correction_l1_j']))
                   for n in ('a','b')}
        storage = {n:dict(kinetic_delta_j=0.,wall_delta_j=0.) for n in budgets}
        with self.assertRaisesRegex(ValueError,'cell acceptance correction'):
            b.verify(budgets,storage,terms)


if __name__=='__main__':
    unittest.main()
