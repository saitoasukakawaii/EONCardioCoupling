"""Resolve forward and reverse axial transport from retained FV face fluxes."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

import audit_complex_periodic as base
from audit_complex_periodic import need

SIDES = ('full', 'reduced')
HEADER = 'window,side,domain,vessel,end,node,external,a,p,q'.split(',')


def transport(dt, flow):
    need(len(dt)==len(flow)>0 and all(math.isfinite(h) and h>0 for h in dt)
         and all(math.isfinite(q) for q in flow), 'invalid flow series')
    volumes = [h*q for h,q in zip(dt, flow)]
    net = math.fsum(volumes)
    forward = math.fsum(max(v, 0.) for v in volumes)
    reverse = math.fsum(max(-v, 0.) for v in volumes)
    # min avoids subtracting two large, nearly equal reverse volumes.
    return dict(net_m3=net, forward_m3=forward, reverse_m3=reverse,
                reverse_from_mean_m3=max(-net, 0.), hidden_reverse_m3=min(forward, reverse),
                reverse_duration_s=math.fsum(h for h,q in zip(dt, flow) if q<0))


def face_layout(layout):
    return {(str(i), name, end, str(v[node]), str(int(v[node] in layout['dom'][i]['ports'])))
            for i,vs in layout['vessels'].items() for name,v in vs.items()
            for end,node in [('in','sn'), ('out','tn')]}


def window(reader, expected, k):
    values = {}
    for _ in range(2*len(expected)):
        row = next(reader, None)
        need(row and len(row)==len(HEADER) and row[0]==str(k) and row[1] in SIDES
             and tuple(row[2:7]) in expected, 'missing or misplaced face')
        key = row[1], row[3], row[4]
        need(key not in values, 'duplicate face')
        values[key] = float(row[-1])
    return values


def check_budget(x, budget, end, label):
    prefix = {'in':'inlet', 'out':'outlet'}[end]
    need(x['net_m3']==budget[prefix+'_m3'] and x['reverse_m3']==budget[prefix+'_reverse_m3'],
         'transport mismatch: '+label)


def audit(states, faces, layout, replay, short):
    n = 1 if short else base.N
    need(len(replay['phases'])==n and len(states)==replay['windows']+1 and
         states[0]['phase']==states[0]['window']==0, 'wrong trace extent')
    if short:
        need(replay['windows']==8, 'wrong diagnostic extent')
    reader = csv.reader(io.StringIO(faces.decode(), newline=''), strict=True)
    need(next(reader)==HEADER, 'wrong face schema')
    expected = face_layout(layout)
    origin = t = states[0]['t_s']
    k = 0
    phases = []
    for p,block in enumerate(replay['phases'],1):
        need(block['phase']==p and block['windows']>0, 'wrong phase')
        dt, samples = [], []
        for w in range(1,block['windows']+1):
            k += 1
            need(k<len(states) and states[k]['phase']==p and states[k]['window']==w,
                 'wrong accepted window')
            end = states[k]['t_s']
            dt.append(end-t)
            t = end
            samples.append(window(reader, expected, k))
        if not short:
            need(base.clock_equal(t, origin+base.T*(p/base.N)), 'wrong phase time')
        metrics = {}
        for _,name,end,_,_ in sorted(expected):
            label = name+'/'+end
            flows = [[r[side,name,end] for r in samples] for side in SIDES]
            item = {}
            for side, values in zip(SIDES, flows):
                x = transport(dt, values)
                budget = block['vessels'][side][name]['sums']
                check_budget(x, budget, end, label)
                item[side] = x
            item['absolute_flow_difference_m3'] = math.fsum(
                h*abs(a-b) for h,a,b in zip(dt,*flows))
            metrics[label] = item
        phases.append(dict(phase=p, end_s=t, faces=metrics))
    need(k==len(states)-1 and next(reader,None) is None, 'unconsumed windows or faces')
    totals = {}
    for label in phases[0]['faces']:
        blocks = [phase['faces'][label] for phase in phases]
        name,end = label.split('/')
        item = {}
        for side in SIDES:
            sums = {key:math.fsum(b[side][key] for b in blocks) for key in blocks[0][side]}
            budget = replay['vessel_budgets'][side][name]['sums']
            check_budget(sums, budget, end, label)
            item[side] = sums
        item['absolute_flow_difference_m3'] = math.fsum(b['absolute_flow_difference_m3'] for b in blocks)
        totals[label] = item
    return dict(windows=k, phases=phases, totals=totals)


def run(root, replay_dir, short):
    manifest = (root/'manifest.json').read_bytes()
    raw = (root/'raw/accepted_states.csv').read_bytes()
    faces = (replay_dir/'faces.csv').read_bytes()
    receipt = (replay_dir/'replay-qualification.json').read_bytes()
    replay = base.strict_json(receipt)
    scope = 'short replay control' if short else 'paired whole-beat FV and BE accounting'
    qraw = (root/('qualification.json' if short else 'continuation-qualification.json')).read_bytes()
    q = base.strict_json(qraw)
    need(q['schema']==replay['schema']==1 and q['status']==replay['status']=='pass' and
         replay['scope']==scope and q['manifest_sha256']==replay['manifest_sha256']==base.sha(manifest)
         and q['input_sha256']['accepted_states.csv']==base.sha(raw)
         and replay['flux_sha256']['faces.csv']==base.sha(faces), 'unbound transport evidence')
    if short:
        need(q['input_sha256']['faces.csv']==base.sha(faces), 'live face mismatch')
    else:
        need(replay['continuation_sha256']==base.sha(qraw), 'wrong continuation receipt')
    layout = base.layout(base.strict_json(manifest))
    columns = {s+'/'+k for s in SIDES for k in layout['states']}
    states = base.rows(raw, columns | {'phase','window','t_s'})
    if not short:
        need(q['origin_s']==states[0]['t_s'] and q['end_s']==states[-1]['t_s'] and
             q['windows']['accepted_windows']==replay['windows'], 'wrong retained clock')
    result = audit(states, faces, layout, replay, short)
    result.update(schema=1, scope=scope, replay_sha256=base.sha(receipt),
                  qualification_sha256=base.sha(qraw))
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('replayed', type=Path)
    parser.add_argument('--short', action='store_true')
    args = parser.parse_args()
    print(json.dumps(run(args.root, args.replayed, args.short), sort_keys=True, indent=2, allow_nan=False))
