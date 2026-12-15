"""Recompute the registered #89 numerical receipts from four immutable ZIPs."""
import argparse
import contextlib
import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
import zipfile

import audit_chamber_work as chambers
import audit_complex_continuation as cont
import audit_complex_energy as energy
import check_coupled_evidence as evidence
import replay_complex_fv as fv
from audit_complex_periodic import need, strict_json

ARCHIVES = {
    'periodic': (16849409030, 'cd390a11c49c84c98735fdd4814dd37119b5a5195b14e1fa9687b9e6224caa62'),
    'retained': (16855602310, '32de40bd6aaae687955f0f5a846ede586647ab3974ce19089c3edb3e5f60d5c1'),
    'chambers': (16855387712, '5ed7a1d73acbb64e8f6548d098cbd15dbe7fbbf268816f36d6b958762befe982'),
    'fv': (16855631408, 'dfe314501eba8999edd9a7b3f8d0cb27e1f2a50af796bb39f7b927872ba61827'),
}


def unpack(source, target):
    for name, (_, expected) in ARCHIVES.items():
        data = (source/(name+'.zip')).read_bytes()
        need(hashlib.sha256(data).hexdigest()==expected, 'unregistered archive: '+name)
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            archive.extractall(target/name)


def match(receipt, actual):
    expected = strict_json(receipt)
    # The upstream negative controls are separate from numerical reproduction.
    need(expected.pop('fault_injections_rejected')==6, 'missing upstream controls')
    # JSON object keys are strings even for integer domain numbers.
    normalized = json.loads(json.dumps(actual, allow_nan=False))
    need(normalized==expected, 'recomputed numerical receipt differs')


def reproduce(folder):
    root, replay, pv = folder/'retained', folder/'fv', folder/'chambers'
    result = evidence.check(root, replay, pv)
    seed = {key:(folder/'periodic'/key).read_bytes() for key in cont.SEED_NAMES}
    raw = {key:(root/'raw'/key).read_bytes() for key in cont.RAW_NAMES}
    c = (root/'continuation-qualification.json').read_bytes()
    e = (root/'energy-qualification.json').read_bytes()
    trajectory = cont.audit(seed, raw)
    match(c, trajectory)
    data = energy.audit(seed['manifest.json'], {k:raw[k] for k in energy.FILES}, c)
    match(e, data)
    trace, summary = chambers.extract(seed['manifest.json'], raw['accepted_states.csv'], c, False, e)
    need(trace==(pv/'pressure-volume.csv').read_bytes() and
         summary==strict_json((pv/'summary.json').read_bytes()), 'chamber replay differs')
    # Only the temporary copy is modified. Reconstruct the FV ledger from
    # cell and face data without using the existing replay receipt as input.
    path = replay/'replayed'/'replay-qualification.json'
    expected = path.read_bytes()
    path.unlink()
    with contextlib.redirect_stdout(io.StringIO()):
        fv.run(root, replay/'replayed', False, False)
    need(path.read_bytes()==expected, 'FV ledger differs')
    paired = data['paired_windows']
    result.update(scope='synthetic seven-vessel retained beat, numerical replay',
                  run_id=49478730666, seed_run_id=cont.RUN,
                  head_sha='8b59ddc45f270a062b126d3158a84c3d007d82e3',
                  archives={k:dict(id=i,sha256=h) for k,(i,h) in ARCHIVES.items()},
                  clock_s=[trajectory[k] for k in ('origin_s','midpoint_s','end_s')],
                  replayed_windows=trajectory['windows']['replayed_windows'],
                  comparisons=paired['comparisons'], channels=paired['channels'],
                  phase_pair_error=trajectory['paired_worst_scaled_error'],
                  continuation_error=trajectory['continuation_worst_scaled_error'],
                  conservation_maxima=trajectory['windows']['maxima'],
                  energy_maxima=data['maxima'], fv_totals=strict_json(expected)['totals'])
    return result, paired['phase_peaks']


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    need(not args.output.exists(), 'new output directory required')
    with tempfile.TemporaryDirectory() as tmp:
        unpack(args.archives, Path(tmp))
        result, peaks = reproduce(Path(tmp))
    payload = json.dumps(result, sort_keys=True, indent=2, allow_nan=False)
    args.output.mkdir()
    with (args.output/'phase-peaks.csv').open('w', newline='', encoding='utf8') as stream:
        writer = csv.DictWriter(stream, fieldnames=['phase','window','t0_s','t1_s','channel',
                                                   'full','reduced','scale','scaled_error'], lineterminator='\n')
        writer.writeheader()
        writer.writerows(peaks)
    (args.output/'summary.json').write_text(payload+'\n', encoding='utf8')
