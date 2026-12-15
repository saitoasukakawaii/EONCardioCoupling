"""Lightweight controls for the archived beat. No network or solver."""
import csv
import json
import math
from pathlib import Path
import tempfile
import unittest

from reproduce_retained_beat import ARCHIVES, match, unpack

REPORT = Path(__file__).parent/'reports'/'retained-beat'


class RetainedBeat(unittest.TestCase):
    def test_match(self):
        receipt = b'{"fault_injections_rejected":6,"domains":{"0":1.25}}'
        match(receipt, {'domains':{0:1.25}})
        with self.assertRaises(ValueError):
            match(receipt, {'domains':{0:1.2500000000000002}})
        with self.assertRaises(ValueError):
            match(receipt, {'domains':{0:math.nan}})

    def test_wrong_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'periodic.zip').write_bytes(b'unregistered')
            with self.assertRaisesRegex(ValueError, 'unregistered archive'):
                unpack(root, root/'out')
            self.assertFalse((root/'out').exists())

    def test_published_peaks(self):
        report = json.loads((REPORT/'summary.json').read_bytes())
        with (REPORT/'phase-peaks.csv').open(newline='') as stream:
            rows = list(csv.DictReader(stream))
        self.assertEqual([int(r['phase']) for r in rows], list(range(1,41)))
        self.assertEqual(report['windows'],5360)
        self.assertEqual(report['replayed_windows'],2680)
        self.assertEqual(report['comparisons'],report['windows']*sum(report['channels'].values()))
        self.assertEqual(set(report['chambers']), {'LV','RV','LA','RA'})
        self.assertEqual(len(report['faces']),14)
        for name,(ident,digest) in ARCHIVES.items():
            self.assertEqual(report['archives'][name],dict(id=ident,sha256=digest))
        for row in rows:
            phase = int(row['phase'])
            a,b = float(row['t0_s']),float(row['t1_s'])
            self.assertTrue(23.2+.02*(phase-1)-1e-12 <= a < b <= 23.2+.02*phase+1e-12)
            err = abs(float(row['full'])-float(row['reduced']))/float(row['scale'])
            self.assertEqual(err,float(row['scaled_error']))
            self.assertTrue(0<=err<=1)
        worst = max(rows,key=lambda r:float(r['scaled_error']))
        for key,value in report['paired_worst'].items():
            self.assertEqual(type(value)(worst[key]),value)


if __name__=='__main__':
    unittest.main()
