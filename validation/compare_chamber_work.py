"""Rebuild full-minus-reduced chamber work from paired accepted states."""
import argparse
import json
import math
from pathlib import Path

import audit_complex_periodic as base
from audit_complex_periodic import need

SIDES = ('full', 'reduced')


def split(p, q, dv, du):
    """Symmetric product difference for outward backward Euler work (SI)."""
    return (-p*dv, -q*du, -.5*(p-q)*(dv+du), -.5*(p+q)*(dv-du))


def chamber(rows, volume, totals):
    keys = [s+'/'+volume for s in SIDES]
    pieces = []
    for old, new in zip(rows, rows[1:]):
        p, q = (new[k[:-1]+'p'] for k in keys)
        dv, du = (new[k]-old[k] for k in keys)
        pieces.append(split(p, q, dv, du))
    full, reduced, pressure, displacement = map(math.fsum, zip(*pieces))
    for value, expected in zip((full, reduced), totals):
        need(math.isfinite(value) and value == expected, 'chamber work receipt mismatch')
    errors = [x-y for x,y,_,_ in pieces]
    delta = math.fsum(errors)
    scale = math.fsum(abs(x) for piece in pieces for x in piece)
    need(math.isfinite(scale) and abs(delta-pressure-displacement) <= 32*math.ulp(scale),
         'work decomposition does not close')
    peak = max(range(len(errors)), key=lambda i:abs(errors[i]))
    row = rows[peak+1]
    return dict(full_j=full, reduced_j=reduced, signed_difference_j=delta,
                rounding_residual_j=math.fsum([delta, -pressure, -displacement]),
                pressure_contribution_j=pressure, volume_increment_contribution_j=displacement,
                absolute_difference_sum_j=math.fsum(map(abs, errors)),
                peak=dict(phase=int(row['phase']), window=int(row['window']),
                          end_s=row['t_s'], signed_difference_j=errors[peak]))


def compare(root, short=False, chamber_dir=None):
    def read(name):
        return (root/name).read_bytes()
    raw = read('raw/accepted_states.csv')
    manifest = read('manifest.json')
    receipt = read('qualification.json' if short else 'continuation-qualification.json')
    summary = ((chamber_dir or root/'chamber-work')/'summary.json').read_bytes()
    q, s = map(base.strict_json, (receipt, summary))
    scope = 'short interval' if short else 'retained whole beat'
    need(s['scope']==scope and q['status']==s['status']=='pass' and q['schema']==s['schema']==1,
         'wrong scope or failed upstream receipt')
    need(s['qualification_sha256']==base.sha(receipt) and
         s['manifest_sha256']==q['manifest_sha256']==base.sha(manifest) and
         s['accepted_states_sha256']==q['input_sha256']['accepted_states.csv']==base.sha(raw),
         'unbound chamber inputs')
    if short:
        need(q['windows']==8 and s['energy_sha256'] is None, 'wrong short case')
    else:
        energy = read('energy-qualification.json')
        e = base.strict_json(energy)
        need(s['energy_sha256']==base.sha(energy) and e['status']=='pass' and
             e['continuation_receipt_sha256']==base.sha(receipt) and
             e['input_sha256']['accepted_states.csv']==base.sha(raw) and
             e['accepted_windows']==q['windows']['accepted_windows']==s['windows'] and
             q['origin_s']==s['start_s'] and q['end_s']==s['end_s'],
             'unbound whole-beat energy receipt')
    layout = base.layout(base.strict_json(manifest))
    fields = {side+'/'+key for side in SIDES for key in layout['states']}
    rows = base.rows(raw, fields | {'phase','window','t_s'})
    check_grid(rows, s, short)
    need(all(rows[0]['full/'+k]==rows[0]['reduced/'+k] for k in layout['states']),
         'different initial states')
    results = {}
    for name, key in layout['chambers'].items():
        targets = [s['trajectories'][side][name]['work_out_be_j'] for side in SIDES]
        results[name] = chamber(rows, key, targets)
    return dict(schema=1, scope=scope, windows=len(rows)-1, chambers=results,
                summary_sha256=base.sha(summary), accepted_states_sha256=base.sha(raw))


def check_grid(rows, summary, short):
    start = summary['start_s']
    need(len(rows)-1==summary['windows']>0 and rows[0]['t_s']==start and
         rows[0]['phase']==rows[0]['window']==0 and rows[-1]['t_s']==summary['end_s'],
         'wrong endpoint coverage')
    phase, window, t = 1, 0, start
    for row in rows[1:]:
        if row['phase'] != phase:
            need(not short and window and row['phase']==phase+1 and
                 base.clock_equal(t, start+base.T*(phase/base.N)), 'wrong phase boundary')
            phase, window = phase+1, 0
        window += 1
        need(row['window']==window and row['t_s']>t, 'wrong accepted window')
        t = row['t_s']
    need((short and len(rows)==9 and phase==1) or
         (not short and phase==base.N and base.clock_equal(t, start+base.T)),
         'incomplete chamber coverage')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--short', action='store_true')
    args = parser.parse_args()
    print(json.dumps(compare(args.root, args.short), indent=2, sort_keys=True, allow_nan=False))
