#!/usr/bin/env python3
"""Exercise numeric/structural rejection on a copy of the archived beat."""
import csv
import hashlib
import io
import json
import pathlib
import sys
from independent_archive_energy import audit


def run(raw, receipt):
    if audit(raw, receipt)['status'] != 'pass':
        raise AssertionError('uncorrupted baseline failed')
    rows = list(csv.reader(io.StringIO(raw.decode('utf-8'))))
    names = rows[0]
    row_idx = 2
    def corrupt(col, value):
        j = names.index(col)
        old = rows[row_idx][j]
        rows[row_idx][j] = str(value(float(old)))
        s = io.StringIO()
        csv.writer(s, lineterminator='\n').writerows(rows)
        rows[row_idx][j] = old
        changed = s.getvalue().encode('utf-8')
        return changed, dict(receipt, sha256=hashlib.sha256(changed).hexdigest())
    for col, delta, expected in (
        ('full_work_0', 1e-6, 'interface_work_j'),
        ('full_hp_0', 1., 'pressure_law_mmhg'),
        ('full_q_0', 1e-9, 'junction_m3'),
        ('full_hv_0', 1., 'node_mass_m3'),
    ):
        report = audit(*corrupt(col, lambda x: x+delta))
        if report['status'] != 'fail' or expected not in report['failed']:
            raise AssertionError((col, report['failed']))
        print('rejected', col, report['failed'])
    for col, val in (('t0', .79), ('full_a_0', 0.)):
        try:
            audit(*corrupt(col, lambda _: val))
        except ValueError as exc:
            print('rejected', col, str(exc))
        else:
            raise AssertionError(col)
    try:
        audit(raw, dict(receipt, sha256='0'*64))
    except ValueError as exc:
        print('rejected digest', str(exc))
    else:
        raise AssertionError('digest')
    print('7 archived-evidence fault injections rejected')


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: test_independent_archive_energy.py beat.csv original_receipt.json')
    run(pathlib.Path(sys.argv[1]).read_bytes(), json.loads(pathlib.Path(sys.argv[2]).read_text()))
