#!/usr/bin/env python3
"""Independent offline review of the immutable targeted B3 recovery archive.

No solver, mapper or production auditor is imported. Large CSV members are
streamed directly from ZIP; the old failed results never count as successes.
"""
import argparse
import ast
import copy
import hashlib
import io
import itertools
import json
import math
import pathlib
import platform
import stat
import zipfile

import numpy as np
import yaml

RUN = 49299538071
PR_HEAD = 'd1b6e3ef8c03e7985f6e45129516332fd0364b09'
ARTIFACT = 16760619368
ARCHIVE_BYTES = 289350565
ARCHIVE_SHA = '615a4cac6d9e00a03d02d6c07c6f2a65d19e2062b881c0f1f49f96d02dcfa8ee'
AUTHOR_BYTES = 72524613
AUTHOR_SHA = '25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b'
DERIVED_SHA = '76c315faf227d456656ae6ceb22c1e0325cb008b56b9741bbfc94eb9e99c75bb'
PREFIX = 'Benchmark3_UpperThoracicAorta/'
AUTHOR_MEMBERS = {
    'NumData/FVM.txt': '28eaafb04b7dcb5e208e8981a1735fcd64ef27881f9fea95a00adbbfe97c3eea',
    'NumData/DCG.txt': 'd4af316870a5f6be9b0b4da84880eb350262a5ce39240892608202235dcee047',
    'NumData/3D.txt': 'e7f61f37273e26adfe23c76a582cefebe03c35283f2b1b7d8b602aad79dadc0f',
    'inflow.txt': '6f1bceebc6875f2e42014fa09c7824088b2e64a9f2426cfbb07182050ba563e0',
    'README.txt': '1fc5c681651363d376801872362b16d2534d531b1529e2b78b2c72d9d9399f40',
}
REVISIONS = {'coupling': '782fa74e82a5ea5017e73433bf410400f62a01cc',
             'cardio0d': '01d285332ca03dda19558f3aeb7b230e3ce13f57',
             'cardio1d': 'bdcadfe75d8cf5201c5008143ec2ad5d664f0e71'}
EXECUTABLE_SHA = 'c592abdada4309b5372b8fa31e20c3039ee92d64701980b051d8df008b448b4a'
OLD_REVISIONS = dict(REVISIONS, coupling='57e40987920b4c5d1d72b3e8d2e228f7e59cd229')
OLD_EXECUTABLE_SHA = 'cd30ce12efff1edc631a50b0346f5fa54d44fc4d3dc834cafed50d628cbeaa8a'
OLD_PLAN_SHA = 'a7712b9da2da8fbb99eecdf78b46e45664c2d4b95fae7cc30c9eff25addbfc4d'
OLD_QUAL_SHA = '046252d776830f4cdcbcc9cc09dd2e57928b7e40bf5a7f1263e13846514fede9'
OLD_ARCHIVE_SHA = '3993ba85a4ae0415a32552732d4bf2dfe1cf7e22e51790bc8b07b635725e5f1c'
LEVELS = {'space_coarse': (16, 32000), 'space_medium': (32, 32000),
          'fine': (64, 32000), 'time_coarse': (64, 8000), 'time_medium': (64, 16000)}
T, CYCLES, SAMPLES = .955, 24, 1000
RP, RD, C = 11752000., 111670000., 1.0163e-8
CHANNELS = ['mid_P', 'mid_Q']
WINDOW = ','.join(['cycle', 'window', 't0_s', 't1_s', 'cfl_dt_s',
                   'requested_in_m3', 'actual_in_m3', 'v1_before_m3', 'v1_after_m3'] +
                  [name + '_2' for name in ('pressure_pa', 'pc_before_pa', 'pc_after_pa',
                    'v0_delta_m3', 'external_m3', 'q0_m3', 'q1_m3')])
WAVE = 'cycle,phase_s,t_s,volume_1d,load_storage,cumulative_in,cumulative_distal,mid_P,mid_Q,mid_A,pc_2'
COMPARISON = 'phase_s,mid_P,mid_Q'
LIMITS = {'global_mass_m3': 1e-12, 'inlet_m3': 2e-15, 'junction_m3': 2e-14,
          'native_mass_m3': 2e-13, 'rcr_distal_m3': 2e-13, 'rcr_port_m3': 2e-13,
          'rcr_pressure_pa': .001, 'rcr_storage_m3': 2e-13}
CHUNK_ROWS = 65536


def need(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def verify_file(path, size, digest):
    need(path.is_file() and path.stat().st_size == size and file_sha(path) == digest,
         'wrong archived bytes: ' + path.name)


def validate_zip(archive, max_total, max_member, max_members):
    entries = archive.infolist()
    need(len(entries) <= max_members and len(entries) == len({i.filename for i in entries}),
         'ambiguous or excessive ZIP entries')
    need(sum(i.file_size for i in entries) <= max_total, 'oversized ZIP')
    for item in entries:
        path = pathlib.PurePosixPath(item.filename)
        need(item.filename and not path.is_absolute() and '..' not in path.parts
             and '\\' not in item.filename and ':' not in item.filename
             and not stat.S_ISLNK(item.external_attr >> 16)
             and not item.flag_bits & 1 and item.file_size <= max_member,
             'unsafe or oversized ZIP member')


def array(data, header=None, delimiter=','):
    if header is not None:
        need(data.split(b'\n', 1)[0].strip().decode('ascii') == header, 'unexpected CSV header')
    values = np.loadtxt(io.BytesIO(data), delimiter=delimiter,
                        skiprows=int(header is not None), ndmin=2)
    need(len(values) > 0 and np.isfinite(values).all(), 'missing or nonfinite numerical data')
    return values


def maximum(values):
    return float(np.max(np.abs(values)))


def same(a, b, tolerance, message):
    a, b = np.asarray(a), np.asarray(b)
    need(a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all()
         and maximum(a - b) <= tolerance, message)


def compare(reference, simulation, column, period=T):
    """Integrate squared linear interpolation error on the union of time knots."""
    for curve in (reference, simulation):
        need(curve.ndim == 2 and len(curve) >= 2 and curve.shape[1] > column
             and np.isfinite(curve).all() and curve[0, 0] == 0
             and curve[-1, 0] == period and np.all(np.diff(curve[:, 0]) > 0),
             'incomplete, unordered or nonfinite phase coverage')
    time = np.union1d(reference[:, 0], simulation[:, 0])
    error = np.interp(time, simulation[:, 0], simulation[:, column]) - np.interp(
        time, reference[:, 0], reference[:, column])
    h, left, right = np.diff(time), error[:-1], error[1:]
    return {'rmse_si': float(np.sqrt(np.sum(h * (left * left + left * right + right * right)) / (3 * period))),
            'integral_error_si_s': float(np.sum(h * (left + right) / 2)),
            'linf_si': maximum(error)}


def inlet_formula(raw):
    expressions = [line.split('=', 1)[1] for line in raw.decode('ascii').splitlines()
                   if line.startswith('inflow=')]
    need(len(expressions) == 1, 'missing original Fourier inlet')
    time = np.linspace(0, T, 10001)

    def evaluate(node):
        if isinstance(node, ast.Constant) and type(node.value) in (int, float):
            return float(node.value)
        if isinstance(node, ast.Name) and node.id in ('PI', 'T', 't'):
            return {'PI': math.pi, 'T': T, 't': time}[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            return evaluate(node.operand) * (1 if isinstance(node.op, ast.UAdd) else -1)
        if isinstance(node, ast.BinOp):
            left, right = evaluate(node.left), evaluate(node.right)
            if isinstance(node.op, ast.Add): return left + right
            if isinstance(node.op, ast.Sub): return left - right
            if isinstance(node.op, ast.Mult): return left * right
            if isinstance(node.op, ast.Div): return left / right
        if (isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
                and node.func.id == 'sin' and len(node.args) == 1 and not node.keywords):
            return np.sin(evaluate(node.args[0]))
        raise ValueError('unsupported Fourier expression')

    flow = evaluate(ast.parse(expressions[0], mode='eval').body) * 1e-6
    need(np.shape(flow) == time.shape and np.isfinite(flow).all(), 'invalid Fourier inlet')
    return np.column_stack((time, flow))


def author_data(path):
    verify_file(path, AUTHOR_BYTES, AUTHOR_SHA)
    with zipfile.ZipFile(path) as outer:
        validate_zip(outer, 256 * 1024**2, 128 * 1024**2, 32)
        derived = outer.read('derived.zip')
        need(sha(derived) == DERIVED_SHA, 'wrong derived author archive')
        with zipfile.ZipFile(io.BytesIO(derived)) as archive:
            validate_zip(archive, 512 * 1024**2, 64 * 1024**2, 512)
            members = {name: archive.read(PREFIX + name) for name in AUTHOR_MEMBERS}
    need(all(sha(members[name]) == value for name, value in AUTHOR_MEMBERS.items()),
         'wrong original author member')
    need(b'tini = 19.045 s' in members['README.txt'] and b'tend = 20.0 s' in members['README.txt'],
         'unexpected author README interval')
    values = array(members['NumData/FVM.txt'], delimiter=None)
    need(values.shape[1] == 5 and np.all(np.diff(values[:, 0]) > 0), 'author FVM layout')
    # The raw table ends at 19.999 s, before the README endpoint of 20 s.
    # The frozen campaign uses the last fully bracketed forcing-aligned beat,
    # [19*T,20*T] = [18.145,19.1] s, never extrapolation or fitted phase.
    cycle = math.floor(values[-1, 0] / T)
    need(cycle == 20 and values[-1, 0] < 20., 'unexpected author coverage')
    lo, hi = (cycle - 1) * T, cycle * T
    need(values[0, 0] <= lo < hi <= values[-1, 0], 'author time coverage')
    time = np.unique(np.r_[lo, values[(values[:, 0] > lo) & (values[:, 0] < hi), 0], hi])
    phase = time - lo
    phase[0], phase[-1] = 0., T
    reference = np.column_stack((phase, np.interp(time, values[:, 0], values[:, 1]) * 1e3,
                                 np.interp(time, values[:, 0], values[:, 2]) * 1e-6))
    return reference, inlet_formula(members['inflow.txt'])


def expected_configuration(cells, steps):
    case = {'boundary': 'rcr', 'cfl_fraction': .75, 'coupling_steps_per_cycle': steps,
            'cycles': CYCLES, 'inlet_file': 'inflow.dat', 'network_yaml': 'network.yaml',
            'samples_per_cycle': SAMPLES,
            'loads': [{'C': C, 'Pc_initial': 0., 'Pout': 0., 'Rd': RD, 'Rp': RP, 'node': 2}],
            'sites': [{'location_m': .120685, 'name': 'mid', 'vessel': 'uta'}]}
    vessel = {'label': 'uta', 'sn': 1, 'tn': 2, 'L': .24137, 'Rp': .012, 'Rd': .012,
              'E': 400000., 'h0': .0012, 'Pd': 9466.6666666667, 'Pinit': 0., 'Pext': 0.,
              'gamma_profile': 9, 'M': cells, 'reconstruction': 'mc', 'wellBalancedArtery': True,
              'inlet': 'external', 'outletType': 'external'}
    return case, {'blood': {'rho': 1060., 'mu': .004, 'sigma': .5},
                  'solver': {'Period': T, 'Ccfl': .8, 'couplingConservativeJunctions': True},
                  'network': [vessel]}


def review_recovery(plan, prior, failed):
    need(prior['source_revisions'] == OLD_REVISIONS and prior['executable_sha256'] == OLD_EXECUTABLE_SHA
         and prior['benchmark'] == failed['benchmark'] == 3 and failed['status'] == 'fail'
         and failed['plan_sha256'] == OLD_PLAN_SHA and set(failed['runs']) == set(LEVELS)
         and all(value['solver_exit'] == 1 and value['grid_status'] == value['paper_status'] == 'not-run'
                 for value in failed['runs'].values()), 'invalid original failed campaign')
    expected = {'source_run_id': 49273332580, 'artifact_id': 16747742085,
                'archive_sha256': OLD_ARCHIVE_SHA, 'prior_plan_sha256': OLD_PLAN_SHA,
                'prior_qualification_sha256': OLD_QUAL_SHA,
                'scope': 'only failed B3 levels; exact original inputs and tolerances'}
    need(plan['recovery'] == expected and plan['source_revisions'] == REVISIONS
         and plan['executable_sha256'] == EXECUTABLE_SHA, 'incorrect recovery provenance')
    restored = copy.deepcopy(plan)
    restored.pop('recovery')
    restored['source_revisions'], restored['executable_sha256'] = OLD_REVISIONS, OLD_EXECUTABLE_SHA
    for name in LEVELS:
        restored['levels'][name]['effective_sha256'] = prior['levels'][name]['effective_sha256']
    need(restored == prior, 'recovery altered original input hashes, resolutions or acceptance gates')
    return expected


class Ledger:
    """Stream the independent RCR state and their signed exchange histories."""
    def __init__(self, steps, inlet, *, cycles=CYCLES, samples=SAMPLES, period=T):
        need(steps >= samples > 0 and steps % samples == 0 and cycles > 0 and period > 0,
             'invalid audit dimensions')
        self.steps, self.inlet, self.cycles, self.period = steps, inlet, cycles, period
        self.count, self.previous_t, self.previous_v = 0, 0., None
        self.previous_pc = [0.]
        self.mass, self.inward, self.distal = 0., 0., 0.
        self.minimum_cfl_margin = math.inf
        self.maxima = {key: 0. for key in LIMITS}
        self.indices = np.repeat(np.arange(cycles) * steps, samples + 1) + np.tile(
            np.arange(samples + 1) * (steps // samples), cycles)
        self.sampled = np.full((len(self.indices), 4), np.nan)

    def measure(self, name, values):
        self.maxima[name] = max(self.maxima[name], maximum(values))
        need(self.maxima[name] <= LIMITS[name], 'independent ' + name + ' gate failed')

    def feed(self, rows):
        need(rows.ndim == 2 and rows.shape[1] == 16 and len(rows) > 0
             and self.count + len(rows) <= self.cycles * self.steps
             and np.isfinite(rows).all(), 'wrong or nonfinite accepted-window data')
        cycle, step, t0, t1, cfl, requested, actual, before, after = rows[:, :9].T
        index = np.arange(self.count, self.count + len(rows))
        need(np.array_equal(cycle, index // self.steps + 1)
             and np.array_equal(step, index % self.steps + 1), 'invalid window identities')
        h = t1 - t0
        expected_t1 = self.period * ((cycle - 1) + step / self.steps)
        need(t0[0] == self.previous_t and np.array_equal(t0[1:], t1[:-1])
             and np.all(h > 0) and np.all(h <= .75 * cfl)
             and np.all(np.abs(t1 - expected_t1) <= 16 * np.spacing(expected_t1)),
             'invalid fixed clocks or CFL')
        need(np.array_equal(before[1:], after[:-1]) and min(before.min(), after.min()) > 0
             and (self.previous_v is None or before[0] == self.previous_v),
             'discontinuous or nonpositive native inventory')
        expected_in = np.interp(np.fmod(t0 + .5 * h, self.period), self.inlet[:, 0], self.inlet[:, 1]) * h
        self.measure('inlet_m3', requested - expected_in)
        self.measure('inlet_m3', actual - expected_in)
        native, combined, distal = after - before - actual, after - before - actual, np.zeros(len(rows))
        new_states = []
        for j in range(1):
            pressure, old, new, delta, external, q0, q1 = rows[:, 9 + 7*j:16 + 7*j].T
            need(old[0] == self.previous_pc[j] and np.array_equal(old[1:], new[:-1]),
                 'discontinuous capacitor history')
            predicted_pc = (C * old + h * pressure / RP) / (C + h * (1 / RP + 1 / RD))
            self.measure('rcr_pressure_pa', new - predicted_pc)
            self.measure('rcr_port_m3', q0 - h * (pressure - new) / RP)
            self.measure('rcr_distal_m3', external + h * new / RD)
            self.measure('rcr_storage_m3', delta - C * (new - old))
            self.measure('rcr_storage_m3', delta - q0 - external)
            self.measure('junction_m3', q0 + q1)
            native -= q1
            combined += delta - external
            distal -= external
            self.previous_pc[j] = float(new[-1])
            new_states.append(new)
        self.measure('native_mass_m3', native)
        cumulative = self.mass + np.cumsum(combined)
        self.measure('global_mass_m3', cumulative)
        inward = self.inward + np.cumsum(actual)
        outward = self.distal + np.cumsum(distal)
        if self.count == 0:
            self.sampled[0] = [before[0], rows[0, 10], 0., 0.]
        first = np.searchsorted(self.indices, self.count + 1, side='left')
        last = np.searchsorted(self.indices, self.count + len(rows), side='right')
        select = self.indices[first:last] - self.count - 1
        self.sampled[first:last] = np.column_stack((after, *new_states, inward, outward))[select]
        self.mass, self.inward, self.distal = float(cumulative[-1]), float(inward[-1]), float(outward[-1])
        self.minimum_cfl_margin = min(self.minimum_cfl_margin, float(np.min(cfl / h)))
        self.previous_t, self.previous_v = float(t1[-1]), float(after[-1])
        self.count += len(rows)

    def finish(self):
        need(self.count == self.cycles * self.steps and np.isfinite(self.sampled).all(),
             'incomplete accepted windows or samples')


def review_windows(stream, steps, inlet, *, chunk_rows=CHUNK_ROWS, cycles=CYCLES, samples=SAMPLES):
    digest = hashlib.sha256()

    def hashed_lines():
        for line in stream:
            digest.update(line)
            yield line

    lines = iter(hashed_lines())
    need(next(lines, b'').strip().decode('ascii') == WINDOW, 'unexpected accepted-window header')
    ledger = Ledger(steps, inlet, cycles=cycles, samples=samples)
    while ledger.count < cycles * steps:
        count = min(chunk_rows, cycles * steps - ledger.count)
        rows = np.loadtxt(itertools.islice(lines, count), delimiter=',', ndmin=2)
        need(len(rows) == count, 'truncated accepted-window stream')
        ledger.feed(rows)
    need(next(lines, None) is None, 'extra accepted-window rows')
    ledger.finish()
    return ledger, digest.hexdigest()


def review(path, author):
    verify_file(path, ARCHIVE_BYTES, ARCHIVE_SHA)
    reference, inlet = author_data(author)
    hashes, curves, results = {}, {}, {}
    with zipfile.ZipFile(path) as archive:
        validate_zip(archive, 3 * 1024**3, 1024**3, 128)

        def read(name, expected=None):
            need(archive.getinfo('evidence/' + name).file_size <= 16 * 1024**2, 'oversized non-streamed member')
            data = archive.read('evidence/' + name)
            hashes[name] = sha(data)
            need(expected is None or hashes[name] == expected, 'digest mismatch: ' + name)
            return data

        def digest_member(name, expected):
            with archive.open('evidence/' + name) as stream:
                hashes[name] = hashlib.file_digest(stream, 'sha256').hexdigest()
            need(hashes[name] == expected, 'digest mismatch: ' + name)

        plan = json.loads(read('plan.json'))
        need(plan['benchmark'] == 3 and plan['period_s'] == T and set(plan['levels']) == set(LEVELS)
             and plan['source_revisions'] == REVISIONS and plan['executable_sha256'] == EXECUTABLE_SHA,
             'wrong registered plan or source revisions')
        prior = json.loads(read('prior/plan.json', OLD_PLAN_SHA))
        failed = json.loads(read('prior/qualification.json', OLD_QUAL_SHA))
        recovery = review_recovery(plan, prior, failed)
        provenance = json.loads(read('author-derived.provenance.json', plan['author_provenance_sha256']))
        author_receipt = json.loads(read('author-receipt.json', provenance['source_receipt_sha256']))
        read('author-metadata.json', author_receipt['metadata_sha256'])
        adapter_log = archive.read('build-paper/Testing/Temporary/LastTest.log')
        need(sha(adapter_log) == '8a838a819d73a8272800268f57b186c1f055c075ee7ae01cc30558f90a52ecae'
             and b'Exact prescribed-pressure BE/RCR regression: both signs, ramp, interface Newton' in adapter_log
             and b'Test Passed.' in adapter_log, 'missing actual recovery boundary regression')
        hashes['adapter_regression_log'] = sha(adapter_log)
        qualification = json.loads(read('qualification.json'))
        need(qualification['status'] == 'pass' and qualification['benchmark'] == 3
             and qualification['plan_sha256'] == hashes['plan.json']
             and set(qualification['runs']) == set(LEVELS)
             and all(value == {'grid_status': 'pass', 'paper_status': 'pass', 'solver_exit': 0}
                     for value in qualification['runs'].values()), 'incomplete recovery qualification')
        need(json.loads(read('run_status.json')) == qualification['runs'], 'recovery status mismatch')
        read('literature_audit.json', qualification['literature_audit_sha256'])
        mapping = json.loads(read('reference_mapping.json', plan['reference_mapping_sha256']))
        need(mapping['source_archive_sha256'] == DERIVED_SHA and
             {x['member']: x['sha256'] for x in mapping['source_members']} ==
             {PREFIX + 'NumData/FVM.txt': AUTHOR_MEMBERS['NumData/FVM.txt']},
             'source mapping mismatch')
        need(mapping['source_members'][0]['phase_origin_s'] == 19*T and mapping['source_members'][0]['period_s'] == T,
             'changed original FVM reference window')
        same(array(read('reference.csv', plan['reference_sha256']), COMPARISON), reference, 1e-10,
             'registered reference differs from original author data')
        suite = json.loads(read('suite.json'))
        need(suite['schema'] == 2 and suite['source_revisions'] == REVISIONS
             and suite['channels'] == plan['channels'] and set(suite['runs']) == set(LEVELS)
             and suite['invariant_configuration'] == {'file': 'plan.json', 'sha256': hashes['plan.json']},
             'suite plan mismatch')
        channels = {channel['name']: channel for channel in plan['channels']}
        need(list(channels) == CHANNELS and len(plan['channels']) == 2, 'wrong observation set')
        for level, (cells, steps) in LEVELS.items():
            inp, out = 'inputs/' + level + '/', 'runs/' + level + '/'
            registered, exported = plan['levels'][level], suite['runs'][level]
            effective = json.loads(read(inp + 'effective.json', registered['effective_sha256']))
            case, network = expected_configuration(cells, steps)
            need(effective['case'] == case and effective['network'] == network
                 and effective['source_revisions'] == REVISIONS
                 and effective['executable_sha256'] == EXECUTABLE_SHA
                 and effective['mapping_sha256'] == registered['mapping_sha256']
                 and registered['dt_s'] == T / steps and registered['mesh_scale'] == 64 // cells,
                 'changed physical settings, topology or resolution')
            need(set(registered['input_sha256']) == {'case.yaml', 'network.yaml', 'inflow.dat'},
                 'wrong input set')
            for name, expected in registered['input_sha256'].items():
                data = read(inp + name, expected)
                need(read(out + name) == data, 'native input copy changed')
                if name == 'inflow.dat':
                    same(array(data, delimiter=None), inlet, 1e-15, 'inlet source mismatch')
                    need(effective['inflow_sha256'] == expected, 'effective inlet digest')
                else:
                    need(yaml.safe_load(data) == (case if name == 'case.yaml' else network),
                         'effective configuration mismatch')
            original_effective = copy.deepcopy(effective)
            original_effective['source_revisions'] = OLD_REVISIONS
            original_effective['executable_sha256'] = OLD_EXECUTABLE_SHA
            restored_bytes = (json.dumps(original_effective, indent=2, sort_keys=True, allow_nan=False) + '\n').encode()
            need(sha(restored_bytes) == prior['levels'][level]['effective_sha256'],
                 'effective configuration changed beyond source/build provenance')
            source_mapping = json.loads(read(inp + 'mapping.json', registered['mapping_sha256']))
            need(source_mapping['generated_inputs'] == registered['input_sha256']
                 and source_mapping['archive_sha256'] == DERIVED_SHA
                 and {item['member']: item['sha256'] for item in source_mapping['members']} ==
                     {PREFIX + key: value for key, value in AUTHOR_MEMBERS.items()}, 'input author mapping mismatch')
            need({item['file'] for item in source_mapping['references']} == {'mid-FVM.csv', 'mid-DCG.csv', 'mid-3D.csv'},
                 'changed original reference set')
            for item in source_mapping['references']:
                read(inp + item['file'], item['sha256'])
            mesh = read(out + 'mesh.csv', exported['native_evidence']['mesh']['sha256']).decode().splitlines()
            need(mesh[0] == 'vessel,cell,x_m' and len(mesh) == cells + 1, 'actual mesh size')
            for i, vessel in enumerate(network['network']):
                for j in range(cells):
                    label, cell, x = mesh[1 + i*cells + j].split(',')
                    need(label == vessel['label'] and cell == str(j)
                         and math.isclose(float(x), (j+.5) * vessel['L'] / cells, rel_tol=1e-12),
                         'actual native coordinate mismatch')
            evidence = exported['native_evidence']
            need(evidence['effective_configuration'] == {'file': inp + 'effective.json', 'sha256': registered['effective_sha256']}
                 and evidence['mesh']['file'] == out + 'mesh.csv'
                 and evidence['execution_log']['file'] == 'runs/' + level + '.log'
                 and evidence['exit_code'] == 0, 'native evidence identity')
            digest_member('runs/' + level + '.log', evidence['execution_log']['sha256'])
            with archive.open('evidence/' + out + 'coupling_windows.csv') as stream:
                ledger, hashes[out + 'coupling_windows.csv'] = review_windows(stream, steps, inlet)
            wave = array(read(out + 'waveforms.csv'), WAVE)
            need(wave.shape == (CYCLES * (SAMPLES + 1), 11)
                 and np.array_equal(wave[:, 0], np.repeat(np.arange(1, CYCLES + 1), SAMPLES + 1))
                 and np.all(wave[:, 9] > 0), 'sample identity or area')
            phase = np.tile(np.linspace(0, T, SAMPLES + 1), CYCLES)
            same(wave[:, 1], phase, 1e-13, 'sample phase grid')
            same(wave[:, 2], T * (wave[:, 0] - 1) + phase, 1e-13, 'sample clock')
            for column, native, tolerance in ((3, 0, 1e-19), (10, 1, 1e-9), (5, 2, 1e-15), (6, 3, 1e-15)):
                same(wave[:, column], ledger.sampled[:, native], tolerance, 'sample not linked to native windows')
            same(wave[:, 4], C * wave[:, 10], 1e-18, 'sample capacitor inventory')
            drift = maximum(wave[:, 3] + wave[:, 4] - wave[0, 3] - wave[0, 4] - wave[:, 5] + wave[:, 6])
            need(drift <= LIMITS['global_mass_m3'], 'sample global inventory')
            tail = wave[-3*(SAMPLES+1):, 7:10].reshape(3, SAMPLES + 1, 3)
            floors = np.array([1., 1e-10, 1e-10]) * math.sqrt(SAMPLES + 1)
            periodicity = float(np.max(np.linalg.norm(np.diff(tail, axis=0), axis=1) /
                                      np.maximum(np.linalg.norm(tail[:-1], axis=1), floors)))
            need(periodicity < 1e-3, 'periodic convergence')
            last = wave[-(SAMPLES+1):][:, [1, 7, 8]].copy()
            last[0, 0], last[-1, 0] = 0., T
            need(exported['file'] == out + 'comparison.csv' and exported['dt_s'] == T / steps
                 and exported['mesh_scale'] == 64 // cells, 'comparison resolution identity')
            need(np.array_equal(last, array(read(out + 'comparison.csv', exported['sha256']), COMPARISON)),
                 'comparison waveform is not the native final beat')
            curves[level] = last
            results[level] = {'accepted_windows': ledger.count, 'cells_per_vessel': cells,
                              'total_cells': cells, 'dt_s': T / steps,
                              'min_cfl_margin': ledger.minimum_cfl_margin, 'maxima': ledger.maxima,
                              'sample_global_drift_m3': drift, 'periodicity_worst_relative_l2': periodicity,
                              'mesh_sha256': hashes[out + 'mesh.csv']}
            print(level + ': independent recovery RCR ledger and waveform pass', flush=True)
        need(len({results[k]['mesh_sha256'] for k in ('space_coarse', 'space_medium', 'fine')}) == 3
             and results['fine']['mesh_sha256'] == results['time_coarse']['mesh_sha256'] == results['time_medium']['mesh_sha256'],
             'actual space/time mesh separation')
        metrics = {}
        for column, name in enumerate(CHANNELS, 1):
            is_pressure = name.endswith('_P')
            limit = (.01 if is_pressure else .02) * maximum(reference[:, column])
            floor = 1e-8 if is_pressure else 1e-15
            expected_limits = {'rmse_si': limit}
            if not is_pressure:
                expected_limits['integral_error_si_s'] = limit * T
            channel = channels[name]
            unit = 'Pa' if is_pressure else 'm3/s'
            need(channel['reference_limits'] == expected_limits
                 and channel['kind'] == ('pressure' if is_pressure else 'flow')
                 and channel['reference'] == {'column': name, 'unit': unit}
                 and channel['simulation'] == {'column': name, 'unit': unit}, 'changed reference limits or units')
            fine = compare(reference, curves['fine'], column)
            need(fine['rmse_si'] <= limit and (is_pressure or abs(fine['integral_error_si_s']) <= limit * T),
                 'original author reference gate failed')
            axes = {}
            for axis in ('space', 'time'):
                need(channel['refinement_limits'][axis] == {'min_order': .5,
                     'max_fine_medium_rmse_si': limit, 'roundoff_rmse_si': floor}, 'refinement limits changed')
                coarse = compare(curves[axis + '_coarse'], curves[axis + '_medium'], column)['rmse_si']
                fine_error = compare(curves[axis + '_medium'], curves['fine'], column)['rmse_si']
                need(coarse > floor and fine_error > floor and fine_error <= limit
                     and math.log2(coarse / fine_error) >= .5, 'refinement gate failed')
                axes[axis] = {'coarse_medium_rmse_si': coarse, 'medium_fine_rmse_si': fine_error,
                              'apparent_order': math.log2(coarse / fine_error)}
            metrics[name] = {'fine_reference_metrics': fine, 'reference_limits': expected_limits, 'refinement': axes}
    return {'schema': 1, 'status': 'pass',
            'scope': 'immutable targeted B3 external native 0D-1D RCR recovery; author FVM midpoint P/Q, terminal BE recurrence, actual spatial and macro-time grids; original failed inputs retained without changed tolerances; not current-source or internal-substep qualification',
            'source_run_id': RUN, 'pr_head': PR_HEAD, 'artifact_id': ARTIFACT, 'archive_bytes': ARCHIVE_BYTES,
            'recovery': recovery, 'original_inputs_byte_identical': 40,
            'effective_configurations_provenance_only': 5,
            'reference_window_s': [19*T, 20*T], 'native_solver_dispatches': 0,
            'archive_sha256': ARCHIVE_SHA, 'author_archive_sha256': AUTHOR_SHA,
            'source_member_sha256': {PREFIX + key: value for key, value in AUTHOR_MEMBERS.items()},
            'source_revisions': REVISIONS, 'declared_executable_sha256': EXECUTABLE_SHA,
            'reviewer_sha256': file_sha(pathlib.Path(__file__)),
            'runtime': {'python': platform.python_version(), 'numpy': np.__version__, 'PyYAML': yaml.__version__},
            'input_sha256': hashes, 'total_accepted_windows': sum(x['accepted_windows'] for x in results.values()),
            'limits': LIMITS, 'levels': results, 'channels': metrics}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=pathlib.Path)
    parser.add_argument('author', type=pathlib.Path)
    parser.add_argument('receipt', type=pathlib.Path)
    args = parser.parse_args()
    need(not args.receipt.exists() and not args.receipt.is_symlink(), 'new receipt required')
    result = review(args.archive, args.author)
    with args.receipt.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    print(json.dumps({key: result[key] for key in ('total_accepted_windows', 'levels', 'channels')}, indent=2))


if __name__ == '__main__':
    main()
