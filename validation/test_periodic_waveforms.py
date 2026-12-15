"""Offline checks of both committed VAL-10c3a exports."""
import csv
import json
import math
import tempfile
import unittest
from pathlib import Path

import export_periodic_waveforms as viewer

ROOT = Path(__file__).parent / 'reports' / 'val10c3a'


class Waveforms(unittest.TestCase):
    def test_snapshot(self):
        page = (ROOT / 'index.html').read_text(encoding='utf8')
        data = json.loads(page.split('const data=', 1)[1].split(';', 1)[0])
        self.assertEqual(data['receipt'], viewer.RECEIPT)
        with (ROOT / 'waveforms.csv').open() as stream:
            rows = [{k: float(v) if v else None for k, v in row.items()}
                    for row in csv.DictReader(stream)]
        self.assertEqual(rows, data['rows'])
        self.assertEqual(len(rows), 41)
        self.assertIsNone(rows[0]['interval_start_s'])
        for i, row in enumerate(rows):
            self.assertEqual(row['phase_index'], i)
            self.assertAlmostEqual(row['endpoint_s'], 22.4 + i * .02)
            self.assertAlmostEqual(row['elapsed_ms'], i * 20)
            if i:
                self.assertAlmostEqual(row['interval_start_s'], rows[i-1]['endpoint_s'])
            for chamber in ('LV', 'RV', 'LA', 'RA'):
                self.assertGreater(row[chamber + '_mL'], 0)
                self.assertTrue(math.isfinite(row[chamber + '_mmHg']))
        self.assertEqual(set(data['net']), set(viewer.base.SITES))
        for site, net in data['net'].items():
            key = site + '_mean_mL_s'
            self.assertIsNone(rows[0][key])
            self.assertAlmostEqual(.02 * math.fsum(r[key] for r in rows[1:]), net)
        self.assertAlmostEqual(data['net']['systemic_out'], 27.7921203763)
        self.assertAlmostEqual(data['net']['pulmonary_out'], 27.7897304465)

    def test_wrong_receipt(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / 'qualification.json').write_bytes(b'{}')
            with self.assertRaisesRegex(ValueError, 'receipt'):
                viewer.export(root, root / 'result')
            self.assertFalse((root / 'result').exists())


if __name__ == '__main__':
    unittest.main()
