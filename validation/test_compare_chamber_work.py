import unittest

from compare_chamber_work import chamber, check_grid, split


class Comparison(unittest.TestCase):
    def test_symmetric_split(self):
        self.assertEqual(split(5, 3, -2, -1), (10, 3, 3, 4))
        self.assertEqual(split(3, 5, -1, -2), (3, 10, -3, -4))
        self.assertEqual(split(2, 2, 3, -3), (-6, 6, 0, -12))

    def test_cancellation(self):
        rows = [dict(phase=1, window=i, t_s=i, **{
            'full/v':v, 'reduced/v':v, 'full/p':4, 'reduced/p':2})
            for i,v in enumerate([3, 2, 3])]
        result = chamber(rows, 'v', [0, 0])
        self.assertEqual(result['signed_difference_j'], 0)
        self.assertEqual(result['absolute_difference_sum_j'], 4)
        self.assertEqual(result['peak']['window'], 1)
        self.assertEqual(result['peak']['signed_difference_j'], 2)
        with self.assertRaisesRegex(ValueError, 'work receipt'):
            chamber(rows, 'v', [1, 0])

    def test_complete_grid(self):
        rows = [dict(phase=i, window=int(i>0), t_s=i*.02) for i in range(41)]
        summary = dict(start_s=0., end_s=.8, windows=40)
        check_grid(rows, summary, False)
        for change in (dict(window=2), dict(phase=22), dict(t_s=.41)):
            bad = rows.copy()
            bad[20] = dict(rows[20], **change)
            with self.assertRaises(ValueError):
                check_grid(bad, summary, False)
        with self.assertRaises(ValueError):
            check_grid(rows[:-1], dict(summary, end_s=.78, windows=39), False)

    def test_short_scope(self):
        rows = [dict(phase=int(i>0), window=i, t_s=i*.00015) for i in range(9)]
        summary = dict(start_s=0., end_s=rows[-1]['t_s'], windows=8)
        check_grid(rows, summary, True)
        with self.assertRaises(ValueError):
            check_grid(rows, summary, False)


if __name__ == '__main__':
    unittest.main()
