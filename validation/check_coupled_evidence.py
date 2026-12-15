"""Cross-check retained continuation, chamber and FV evidence without a solver."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import compare_chamber_work
import face_transport
from audit_complex_periodic import need, strict_json, N

SHORT = {'accepted_states.csv', 'ports.csv', 'cells.csv', 'faces.csv'}
ENERGY = {'accepted_states.csv', 'ports.csv', 'domains.csv', 'windows.csv', 'full.csv', 'reduced.csv'}
WHOLE = ENERGY | {'replay.csv', 'seed-roundtrip.chk', 'mid.chk', 'mid-restored.chk',
                  'full-final.chk', 'replay-final.chk'}


def digest(path):
    with path.open('rb') as stream:
        sha = hashlib.sha256()
        for chunk in iter(lambda: stream.read(1024*1024), b''):
            sha.update(chunk)
        return sha.hexdigest()


def verify_files(root, claimed, required):
    need(set(claimed)==required, 'incomplete or unexpected file set')
    for name in sorted(required):
        need(digest(root/name)==claimed[name], 'changed file: '+name)


def restart(files, seed):
    need(files['seed-roundtrip.chk']==seed and
         files['mid.chk']==files['mid-restored.chk'] and
         files['full-final.chk']==files['replay-final.chk'] and
         len({seed, files['mid.chk'], files['full-final.chk']})==3,
         'checkpoint progression or replay mismatch')


def check(root, fv=None, chambers=None, short=False):
    if short:
        need(fv is None and chambers is None, 'short control requires one directory')
        fv, chambers = root, root/'chamber-work'
    else:
        need(fv is not None and chambers is not None, 'both downstream artifacts required')
    need((root/'solver.exit').read_text().strip()=='0', 'solver failed')
    replay = fv/'replayed'
    qual = root/('qualification.json' if short else 'continuation-qualification.json')
    q = strict_json(qual.read_bytes())
    r = strict_json((replay/'replay-qualification.json').read_bytes())
    c = strict_json((chambers/'summary.json').read_bytes())
    verify_files(root/'raw', q['input_sha256'], SHORT if short else WHOLE)
    verify_files(replay, r['flux_sha256'], {'cells.csv','faces.csv'})
    need(digest(chambers/'pressure-volume.csv')==c['trace_sha256'], 'changed PV trace')
    sha = (root/('coupling-sha.txt' if short else 'coupling-continuation-sha.txt')).read_text().strip()
    need(len(sha)==40 and all(x in '0123456789abcdef' for x in sha), 'invalid coupling revision')
    if short:
        need(r['seed_sha256']==digest(root/'raw/seed.chk') and
             all(q['input_sha256'][k]==v for k,v in r['flux_sha256'].items()),
             'short replay differs from live evidence')
        paired = q['paired_windows']
    else:
        for name in ('cardio0d-sha.txt', 'cardio1d-sha.txt'):
            need((root/name).read_bytes()==(fv/name).read_bytes(), 'different upstream revision')
        need(sha==(fv/'coupling-sha.txt').read_text().strip(), 'different replay revision')
        energy = root/'energy-qualification.json'
        e = strict_json(energy.read_bytes())
        need(e['input_sha256']=={k:q['input_sha256'][k] for k in ENERGY} and
             e['manifest_sha256']==q['manifest_sha256'] and r['energy_sha256']==digest(energy),
             'different energy inputs')
        seed = digest(root/'source-converged.chk')
        need(r['seed_sha256']==q['source_checkpoint_sha256']==seed and
             q['source_qualification_sha256']==digest(root/'qualification.json') and
             q['source_run_id']==r['source_run_id']==49450674242, 'different periodic seed')
        need(seed=='944425af2c06d8ce4e3480ca9ef17b3ef2daf79e232b2f3146e5455c31545d5a' and
             q['source_head_sha']=='b5368531d3f5cb5c5e1304f4eae9d7e8bdaa5e02' and
             q['source_qualification_sha256']=='80c4cd80bd8ec575bc2a8ef4d4fe1cc89749d5b2bebaca742f137e208aff581c',
             'unregistered periodic seed')
        restart(q['input_sha256'], seed)
        need(len(r['phases'])==N and q['windows']['replayed_windows']==
             sum(p['windows'] for p in r['phases'][N//2:]), 'incomplete restart coverage')
        paired = e['paired_windows']
    need(paired==r['paired_windows'] and paired['windows']==r['windows']==c['windows'],
         'inconsistent paired windows')
    worst = paired['worst']['scaled_error']
    need(math.isfinite(worst) and 0<=worst<=1, 'invalid paired discrepancy')
    work = compare_chamber_work.compare(root, short, chambers)
    faces = face_transport.run(root, replay, short)
    return dict(schema=1, scope='short control' if short else 'whole-beat evidence consistency',
                coupling_revision=sha, windows=r['windows'], paired_worst=paired['worst'],
                qualification_sha256=digest(qual), chamber_summary_sha256=work['summary_sha256'],
                replay_sha256=faces['replay_sha256'], chambers=work['chambers'], faces=faces['totals'])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--fv', type=Path)
    parser.add_argument('--chambers', type=Path)
    parser.add_argument('--short', action='store_true')
    args = parser.parse_args()
    report = check(args.root, args.fv, args.chambers, args.short)
    print(json.dumps(report, sort_keys=True, indent=2, allow_nan=False))
