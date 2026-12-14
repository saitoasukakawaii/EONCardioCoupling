#!/usr/bin/env python3
"""Independent phase-aligned full-field periodicity and flow ledger audit."""
import csv
import hashlib
import json
import math
import pathlib
import re
import sys
import tempfile

# Fixed by tests/test_native_periodic.cpp, not adjustable by evidence metadata.
PREFIX = ['phase_s', 'p_aorta', 'p_distal_artery', 'p_proximal_vein', 'p_venous_return',
          'q_h_Ain', 'q_h_Vout', 'q_artery_in', 'q_artery_out', 'q_vein_in', 'q_vein_out',
          'q_b_Aout', 'q_b_Vin']
JUNCTIONS = (('h_Ain', 'artery_in'), ('artery_out', 'b_Aout'),
             ('b_Vin', 'vein_in'), ('vein_out', 'h_Vout'))
STATE_0D = {'p': .01, 'v': .005, 'q': .01, 'motion': 1e-6, 'ppc': .01}
PRESSURE_ABS, FLOW_ABS, RELATIVE = 1., 1e-9, 1e-3


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError('duplicate metadata key: ' + key)
        result[key] = value
    return result


def reject_constant(value):
    raise ValueError('nonfinite JSON constant: ' + value)


def finite_number(value, name):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError('invalid finite number: ' + name)
    return value


def state_tolerance(name):
    match = re.fullmatch(r'd[02]_(p|v|q|motion|ppc)_(0|[1-9][0-9]*)', name)
    if match:
        return STATE_0D[match[1]]
    if re.fullmatch(r'v_(artery|vein)_(area|flow|history)_(0|[1-9][0-9]*)', name):
        return 1e-9
    raise ValueError('unrecognized native state channel: ' + name)


def read(path):
    with path.open(newline='', encoding='utf-8') as stream:
        reader = csv.reader(stream, strict=True)
        names = next(reader, None)
        if (not names or names[:len(PREFIX)] != PREFIX or len(names) <= len(PREFIX)
                or len(set(names)) != len(names)):
            raise ValueError('invalid waveform columns')
        for name in names[len(PREFIX):]:
            state_tolerance(name)
        rows = []
        for row in reader:
            if len(row) != len(names):
                raise ValueError('malformed waveform row')
            rows.append([float(value) for value in row])
    if len(rows) != 40 or not all(math.isfinite(x) for row in rows for x in row):
        raise ValueError('incomplete or nonfinite phase grid')
    for i, row in enumerate(rows, 1):
        if abs(row[0] - .8*i/40) > 1e-14:
            raise ValueError('phase grid mismatch')
    return names, rows


def audit(a, b, metadata):
    names, x = read(a)
    other, y = read(b)
    if names != other:
        raise ValueError('mismatched waveform channels')
    info = json.loads(metadata.read_text(encoding='utf-8'), object_pairs_hook=unique_object,
                      parse_constant=reject_constant)
    if not isinstance(info, dict):
        raise ValueError('invalid metadata object')
    cycles, stable = info['cycles'], info['stable_cycles']
    if (type(cycles) is not int or type(stable) is not int or not 3 <= cycles <= 100
            or not 2 <= stable < cycles or info['next_beat_exact_replay'] is not True):
        raise ValueError('missing convergence or replay receipt')
    reported = finite_number(info['reported_error'], 'reported_error')
    drift = finite_number(info['inventory_drift_m3'], 'inventory_drift_m3')
    if not 0 <= reported <= 1 or not 0 <= drift < 1e-9:
        raise ValueError('invalid reported convergence or inventory drift')
    for key, expected in (('pressure_abs_pa', PRESSURE_ABS), ('flow_abs_m3_s', FLOW_ABS),
                          ('relative', RELATIVE)):
        if finite_number(info[key], key) != expected:
            raise ValueError('metadata changes registered tolerance: ' + key)
    state_abs = [state_tolerance(name) for name in names[len(PREFIX):]]
    declared = info['state_tolerances']
    if (not isinstance(declared, list) or len(declared) != len(state_abs)
            or any(finite_number(value, 'state_tolerances') != expected
                   for value, expected in zip(declared, state_abs))):
        raise ValueError('metadata changes registered state tolerances')
    abs_tol = [PRESSURE_ABS]*4 + [FLOW_ABS]*8 + state_abs
    worst = (0., '', 0.)
    mass = 0.
    for u, v in zip(x, y):
        if u[0] != v[0]:
            raise ValueError('mismatched phase')
        for k, (s, t, at) in enumerate(zip(u[1:], v[1:], abs_tol), 1):
            error = abs(s-t)/(at+RELATIVE*max(abs(s), abs(t)))
            if not math.isfinite(error):
                raise ValueError('nonfinite reconstructed phase error')
            if error > worst[0]:
                worst = error, names[k], u[0]
        for row in (u, v):
            q = dict(zip(names, row))
            for left, right in JUNCTIONS:
                residual = abs(q['q_'+left]+q['q_'+right])
                if not math.isfinite(residual):
                    raise ValueError('nonfinite junction residual')
                mass = max(mass, residual)
    if worst[0] > 1 or mass > 1e-10:
        raise ValueError(f'periodic or mass audit failed: {worst}, {mass}')
    return {'status': 'pass', 'scope': 'synthetic native all-field periodic replay',
            'cycles': cycles, 'channels': len(names)-1, 'phases': len(x),
            'max_scaled_error': worst[0], 'worst_channel': worst[1], 'worst_phase_s': worst[2],
            'max_bin_average_junction_flow_m3_s': mass, 'inventory_drift_m3': drift,
            'previous_sha256': hashlib.sha256(a.read_bytes()).hexdigest(),
            'next_sha256': hashlib.sha256(b.read_bytes()).hexdigest(),
            'metadata_sha256': hashlib.sha256(metadata.read_bytes()).hexdigest()}


def self_test():
    # Manufactured evidence, not a native solver run or completeness certificate.
    names = PREFIX + ['d0_p_0', 'd2_v_0', 'v_artery_area_0', 'v_vein_flow_0']
    values = [[.8*i/40] + [10000.]*4 + [0.]*8 + [80., 40., 1e-5, 1e-6]
              for i in range(1, 41)]
    good = {'cycles': 4, 'stable_cycles': 2, 'reported_error': .5,
            'relative': RELATIVE, 'pressure_abs_pa': PRESSURE_ABS,
            'flow_abs_m3_s': FLOW_ABS, 'inventory_drift_m3': 0.,
            'next_beat_exact_replay': True, 'state_tolerances': [.01, .005, 1e-9, 1e-9]}
    with tempfile.TemporaryDirectory() as directory:
        a, b, meta = [pathlib.Path(directory)/name for name in ('a.csv', 'b.csv', 'meta.json')]
        def write(path, header, rows):
            with path.open('w', newline='', encoding='utf-8') as stream:
                csv.writer(stream).writerows([header] + rows)
        def rejected(label):
            try:
                audit(a, b, meta)
            except (ValueError, KeyError, OverflowError, csv.Error):
                return
            raise AssertionError('accepted corrupted evidence: ' + label)
        write(a, names, values)
        write(b, names, values)
        meta.write_text(json.dumps(good), encoding='utf-8')
        if audit(a, b, meta)['status'] != 'pass':
            raise AssertionError('valid arithmetic evidence rejected')
        mutations = [('inventory_drift_m3', float('nan')), ('inventory_drift_m3', -1e-12),
                     ('inventory_drift_m3', 1e-9), ('next_beat_exact_replay', 'false'),
                     ('cycles', 4.5), ('stable_cycles', True), ('cycles', 101),
                     ('stable_cycles', 4), ('reported_error', 2.),
                     ('pressure_abs_pa', 100.), ('flow_abs_m3_s', 1e-6),
                     ('relative', .1), ('state_tolerances', [1., .005, 1e-9, 1e-9])]
        for key, value in mutations:
            meta.write_text(json.dumps(dict(good, **{key: value})), encoding='utf-8')
            rejected(key)
        meta.write_text(json.dumps(good)[:-1]+', "cycles": 4}', encoding='utf-8')
        rejected('duplicate JSON key')
        meta.write_text(json.dumps(good), encoding='utf-8')
        for label, header, rows in (
            ('swapped pressure columns', [names[0], names[2], names[1]]+names[3:], values),
            ('unknown state', names[:-1]+['unknown'], values),
            ('surplus CSV value', names, [values[0]+[0.]]+values[1:]),
            ('truncated CSV', names, values[:-1]),
            ('nonfinite state', names, [values[0][:-1]+[float('nan')]]+values[1:]),
            ('phase mismatch', names, [[.03]+values[0][1:]]+values[1:]),
            ('pressure mismatch', names, [[values[0][0], 20000.]+values[0][2:]]+values[1:]),
            ('junction imbalance', names, [values[0][:5]+[1e-8]+values[0][6:]]+values[1:])):
            write(b, header, rows)
            rejected(label)
    print('native periodic audit: arithmetic control and 22 corruption cases passed')


if __name__ == '__main__':
    if sys.argv[1:] == ['--self-test']:
        self_test()
    else:
        if len(sys.argv) != 5:
            raise SystemExit('usage: verify_native_periodic.py previous.csv next.csv metadata.json audit.json')
        result = audit(*(pathlib.Path(x) for x in sys.argv[1:4]))
        text = json.dumps(result, indent=2, sort_keys=True, allow_nan=False)
        pathlib.Path(sys.argv[4]).write_text(text+'\n', encoding='utf-8')
        print(text)
