#!/usr/bin/env python3
"""Small independent controls for the archived B3 recovery reviewer; no native solves."""
import hashlib
import io
import math
import pathlib
import tempfile
import unittest
import warnings
import zipfile

import numpy as np

import review_boileau_b3 as reviewer


def fixture():
    """Twelve exact discrete RC windows with distinct, signed port commands."""
    rows, old, volume, clock = [], [0.], .001, 0.
    inlet = np.array([[0., 3e-6], [reviewer.T, 3e-6]])
    for index in range(12):
        cycle, step = index // 4 + 1, index % 4 + 1
        end = reviewer.T * (cycle - 1 + step / 4)
        dt, delivered = end - clock, 3e-6 * (end - clock)
        row, total = [cycle, step, clock, end, 1., delivered, delivered, volume], 0.
        loads = []
        for node in range(1):
            pressure = (80. if index % 2 else -30.) * (node + 1)
            decay = 1. / (1. + dt * (1. / reviewer.RP + 1. / reviewer.RD) / reviewer.C)
            new = decay * (old[node] + dt * pressure / (reviewer.RP * reviewer.C))
            inflow = dt * (pressure - new) / reviewer.RP
            distal = -dt * new / reviewer.RD
            delta = reviewer.C * (new - old[node])
            loads.extend([pressure, old[node], new, delta, distal, inflow, -inflow])
            total -= inflow
            old[node] = new
        volume += delivered + total
        rows.append(row + [volume] + loads)
        clock = end
    return np.array(rows), inlet


def stream(rows, header=reviewer.WINDOW):
    output = io.StringIO()
    np.savetxt(output, rows, delimiter=',', header=header, comments='', fmt='%.17g')
    return io.BytesIO(output.getvalue().encode())


class LedgerControls(unittest.TestCase):
    def setUp(self):
        self.rows, self.inlet = fixture()

    def review(self, rows=None, header=reviewer.WINDOW):
        return reviewer.review_windows(stream(self.rows if rows is None else rows, header),
                                       4, self.inlet, chunk_rows=5, cycles=3, samples=2)

    def test_accepts_signed_single_load_across_chunk_boundaries(self):
        ledger, digest = self.review()
        self.assertEqual(ledger.count, 12)
        self.assertEqual(ledger.sampled.shape, (9, 4))
        self.assertEqual(digest, hashlib.sha256(stream(self.rows).getvalue()).hexdigest())
        for key, value in ledger.maxima.items():
            self.assertLessEqual(value, reviewer.LIMITS[key])
        self.assertLess(ledger.maxima['rcr_pressure_pa'], 1e-12)
        np.testing.assert_array_equal(ledger.sampled[[2, 3]], np.tile(ledger.sampled[2], (2, 1)))

    def test_rejects_nonfinite(self):
        self.rows[7, 9] = np.nan
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            self.review()

    def test_rejects_duplicate_window(self):
        self.rows[7, 1] = self.rows[6, 1]
        with self.assertRaisesRegex(ValueError, 'identities'):
            self.review()

    def test_rejects_clock_gap_across_chunks(self):
        self.rows[5, 2] += 1e-4
        with self.assertRaisesRegex(ValueError, 'clocks'):
            self.review()

    def test_rejects_cfl_violation(self):
        self.rows[3, 4] = 1e-3
        with self.assertRaisesRegex(ValueError, 'CFL'):
            self.review()

    def test_rejects_history_change_in_load(self):
        self.rows[5, 10] += 1e-2
        with self.assertRaisesRegex(ValueError, 'capacitor history'):
            self.review()

    def test_rejects_load_recurrence_change(self):
        self.rows[-1, 11] += .01
        with self.assertRaisesRegex(ValueError, 'rcr_pressure_pa'):
            self.review()

    def test_rejects_wrong_signed_domain_exchange(self):
        self.rows[5, 15] *= -1
        with self.assertRaisesRegex(ValueError, 'junction_m3'):
            self.review()

    def test_rejects_distal_sign_change(self):
        self.rows[6, 13] *= -1
        with self.assertRaisesRegex(ValueError, 'rcr_distal_m3'):
            self.review()

    def test_rejects_inlet_unit_change(self):
        self.rows[0, 6] *= 1000
        with self.assertRaisesRegex(ValueError, 'inlet_m3'):
            self.review()

    def test_rejects_inventory_history_change(self):
        self.rows[5, 7] += 1e-6
        with self.assertRaisesRegex(ValueError, 'inventory'):
            self.review()

    def test_rejects_nonpositive_inventory(self):
        self.rows[:, 7:9] -= .002
        with self.assertRaisesRegex(ValueError, 'inventory'):
            self.review()

    def test_rejects_cumulative_drift_below_each_local_limit(self):
        self.rows[:, 7] += np.arange(12) * 1e-13
        self.rows[:, 8] += np.arange(1, 13) * 1e-13
        with self.assertRaisesRegex(ValueError, 'global_mass_m3'):
            self.review()

    def test_rejects_truncated_stream(self):
        with self.assertRaisesRegex(ValueError, 'truncated'):
            self.review(self.rows[:-1])

    def test_rejects_extra_stream_row(self):
        with self.assertRaisesRegex(ValueError, 'extra'):
            self.review(np.vstack((self.rows, self.rows[-1:])))

    def test_rejects_relabelled_terminal(self):
        with self.assertRaisesRegex(ValueError, 'header'):
            self.review(header=reviewer.WINDOW.replace('pressure_pa_2', 'pressure_pa_5'))


class FormatAndReferenceControls(unittest.TestCase):
    def test_exact_piecewise_linear_integral(self):
        reference = np.array([[0., 0.], [reviewer.T, 0.]])
        simulation = np.array([[0., 0.], [(reviewer.T / 2), .5], [reviewer.T, 1.]])
        result = reviewer.compare(reference, simulation, 1)
        self.assertAlmostEqual(result['rmse_si'], math.sqrt(1 / 3))
        self.assertAlmostEqual(result['integral_error_si_s'], (reviewer.T / 2))
        self.assertEqual(result['linf_si'], 1.)

    def test_rejects_incomplete_reference_without_extrapolation(self):
        with self.assertRaisesRegex(ValueError, 'coverage'):
            reviewer.compare(np.array([[.01, 0.], [reviewer.T, 0.]]), np.array([[0., 0.], [reviewer.T, 1.]]), 1)

    def test_rejects_unordered_reference(self):
        with self.assertRaisesRegex(ValueError, 'coverage'):
            reviewer.compare(np.array([[0., 0.], [0., 1.], [reviewer.T, 2.]]), np.array([[0., 0.], [reviewer.T, 1.]]), 1)

    def test_rejects_nonfinite_reference(self):
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            reviewer.compare(np.array([[0., 0.], [reviewer.T, np.nan]]), np.array([[0., 0.], [reviewer.T, 1.]]), 1)

    def test_rejects_array_broadcasting(self):
        with self.assertRaisesRegex(ValueError, 'shape'):
            reviewer.same(np.zeros((2, 1)), np.zeros((2,)), 0., 'shape mismatch')

    def test_fourier_is_restricted_and_in_si(self):
        inlet = reviewer.inlet_formula(b'inflow=2+sin(2*PI*t/T)\n')
        self.assertAlmostEqual(inlet[0, 1], 2e-6)
        self.assertAlmostEqual(inlet[2500, 1], 3e-6)
        with self.assertRaisesRegex(ValueError, 'unsupported'):
            reviewer.inlet_formula(b'inflow=__import__("os").system("false")\n')

    def test_rejects_wrong_archive_bytes(self):
        with tempfile.TemporaryDirectory() as temp:
            path = pathlib.Path(temp) / 'artifact.zip'
            path.write_bytes(b'wrong')
            with self.assertRaisesRegex(ValueError, 'wrong archived bytes'):
                reviewer.verify_file(path, 5, '0' * 64)

    def test_zip_rejection_controls(self):
        for name in ('../escape', '/absolute', 'C:/drive', 'a\\b'):
            with self.subTest(name=name), io.BytesIO() as buffer:
                with zipfile.ZipFile(buffer, 'w') as archive:
                    archive.writestr(name, b'x')
                with zipfile.ZipFile(buffer) as archive, self.assertRaisesRegex(ValueError, 'unsafe'):
                    reviewer.validate_zip(archive, 1024, 1024, 4)

    def test_rejects_duplicate_and_oversized_zip(self):
        with io.BytesIO() as buffer:
            with zipfile.ZipFile(buffer, 'w') as archive, warnings.catch_warnings():
                warnings.simplefilter('ignore', UserWarning)
                archive.writestr('same', b'12')
                archive.writestr('same', b'34')
            with zipfile.ZipFile(buffer) as archive, self.assertRaisesRegex(ValueError, 'ambiguous'):
                reviewer.validate_zip(archive, 1024, 1024, 4)
        with io.BytesIO() as buffer:
            with zipfile.ZipFile(buffer, 'w') as archive:
                archive.writestr('large', b'1234')
            with zipfile.ZipFile(buffer) as archive, self.assertRaisesRegex(ValueError, 'oversized'):
                reviewer.validate_zip(archive, 3, 3, 4)


class RecoveryControls(unittest.TestCase):
    def fixture(self):
        import copy
        prior = {'source_revisions': reviewer.OLD_REVISIONS,
                 'executable_sha256': reviewer.OLD_EXECUTABLE_SHA,
                 'benchmark': 3, 'levels': {name: {'effective_sha256': 'old', 'dt_s': reviewer.T / steps}
                    for name, (_, steps) in reviewer.LEVELS.items()},
                 'channels': [{'reference_limits': {'rmse_si': 1.}}]}
        failed = {'benchmark': 3, 'status': 'fail', 'plan_sha256': reviewer.OLD_PLAN_SHA,
                  'runs': {name: {'solver_exit': 1, 'grid_status': 'not-run', 'paper_status': 'not-run'}
                           for name in reviewer.LEVELS}}
        plan = copy.deepcopy(prior)
        plan.update(source_revisions=reviewer.REVISIONS, executable_sha256=reviewer.EXECUTABLE_SHA,
            recovery={'source_run_id': 49273332580, 'artifact_id': 16747742085,
                      'archive_sha256': reviewer.OLD_ARCHIVE_SHA, 'prior_plan_sha256': reviewer.OLD_PLAN_SHA,
                      'prior_qualification_sha256': reviewer.OLD_QUAL_SHA,
                      'scope': 'only failed B3 levels; exact original inputs and tolerances'})
        for level in plan['levels'].values(): level['effective_sha256'] = 'new'
        return plan, prior, failed

    def test_only_build_provenance_may_change(self):
        plan, prior, failed = self.fixture()
        self.assertEqual(reviewer.review_recovery(plan, prior, failed), plan['recovery'])

    def test_rejects_relaxed_reference_gate(self):
        plan, prior, failed = self.fixture()
        plan['channels'][0]['reference_limits']['rmse_si'] = 2.
        with self.assertRaisesRegex(ValueError, 'acceptance gates'):
            reviewer.review_recovery(plan, prior, failed)

    def test_rejects_changed_time_grid(self):
        plan, prior, failed = self.fixture()
        plan['levels']['fine']['dt_s'] *= 2
        with self.assertRaisesRegex(ValueError, 'resolutions'):
            reviewer.review_recovery(plan, prior, failed)

    def test_rejects_accepted_old_result_as_retry(self):
        plan, prior, failed = self.fixture()
        failed['runs']['fine']['solver_exit'] = 0
        with self.assertRaisesRegex(ValueError, 'original failed'):
            reviewer.review_recovery(plan, prior, failed)

    def test_rejects_unrelated_upstream_change(self):
        plan, prior, failed = self.fixture()
        plan['source_revisions'] = dict(reviewer.REVISIONS, cardio1d='0'*40)
        with self.assertRaisesRegex(ValueError, 'recovery provenance'):
            reviewer.review_recovery(plan, prior, failed)


if __name__ == '__main__':
    unittest.main()
