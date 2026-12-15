"""Bind native 1D replay to retained paired states and audit one phase at a time."""
import argparse
import csv
import hashlib
import json
import math
import pathlib
from itertools import groupby, islice

import audit_complex_continuation as cont
import audit_complex_energy as be
import audit_complex_fv as fv
import complex_vessel_balance as balance
import audit_complex_periodic as base
from audit_complex_continuation import integer, number, need
from complex_pair import compare_records


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def bind(root, manifest):
    path = root/'continuation-qualification.json'
    c = base.strict_json(path.read_bytes())
    e = base.strict_json((root/'energy-qualification.json').read_bytes())
    for r in (c,e):
        need(r['schema']==1 and r['status']=='pass' and r['manifest_sha256']==base.sha(manifest),
             'missing matching upstream qualification')
    need(c['source_run_id']==cont.RUN and c['source_head_sha']==cont.HEAD and
         c['source_checkpoint_sha256']==digest(root/'source-converged.chk') and
         e['continuation_receipt_sha256']==digest(path), 'wrong seed or receipt')
    for name in cont.RAW_NAMES:
        h = digest(root/'raw'/name)
        need(c['input_sha256'][name]==h, 'continuation input changed')
        if name in be.FILES:
            need(e['input_sha256'][name]==h, 'energy input changed')
    need(c['windows']['accepted_windows']==e['accepted_windows'] and
         c['end_s']==c['origin_s']+base.T, 'wrong beat extent')
    return c,e


def port_rows(data, states, layout):
    rows = iter(cont.records(data,cont.PORT_HEADER))
    for k,(index,_,_) in enumerate(states[1:],1):
        seen = set()
        for _ in layout['incidence']:
            r = next(rows,None)
            need(r is not None and (integer(r['phase']),integer(r['window']))==index,'port sequence')
            i,j = integer(r['domain']),integer(r['port'])
            label = layout['ports'][i][j]
            need(label not in seen and layout['incidence'][label]=='p/'+r['junction'],'port binding')
            seen.add(label)
            for side in be.SIDES:
                w = r['work_'+side+'_j']
                need((w=='')==(i in layout['nodes']), 'work provenance')
                yield (k,side,i,j),dict(p=number(r['p_'+side+'_pa']),v=number(r['v_'+side+'_m3']),
                                         w=number(w) if w else None)
    need(next(rows,None) is None,'extra port data')


def write_input(path, layout, states, ports):
    with path.open('x') as f:
        print(len(states)-1,file=f)
        for k,(_,t1,new) in enumerate(states[1:],1):
            _,t0,old = states[k-1]
            print(k,t0,t1,file=f)
            for j,side in enumerate(be.SIDES):
                print(side,file=f)
                for i,vs in layout['vessels'].items():
                    print(i,file=f)
                    for p,node in enumerate(layout['dom'][i]['ports']):
                        r = ports[k,side,i,p]
                        print(node,r['p'],r['v'],r['w'],file=f)
                    for name,v in vs.items():
                        print(name,file=f)
                        for cell in range(v['M']):
                            key = f'd{i}/{name}/{cell}/'
                            print(*(x[j][key+t] for x in (old,new) for t in ('a','q')),file=f)


def block(stream, name, size, count):
    # These numeric and identifier CSV fields never contain embedded newlines.
    data = b''.join(islice(stream,size*2*count))
    return fv.indexed((fv.HEADERS[name]+'\n').encode()+data,name,size,count)


def audit(directory, layout, states, ports, phases):
    offset = 0
    summaries = []
    with (directory/'cells.csv').open('rb') as cells, (directory/'faces.csv').open('rb') as faces:
        for f,name in ((cells,'cells.csv'),(faces,'faces.csv')):
            need(f.readline().decode().rstrip()==fv.HEADERS[name],'wrong flux schema')
        for p,group in groupby(states[1:],key=lambda x:x[0][0]):
            need(p==len(summaries)+1,'out of order phase')
            n = sum(1 for _ in group)
            part = states[offset:offset+n+1]
            if phases==base.N:
                need(base.clock_equal(part[-1][1],states[0][1]+base.T*(p/base.N)), 'phase endpoint')
            result,maxima,physics = fv.reconcile(layout,part,block(cells,'cells.csv',29,n),
                                                 block(faces,'faces.csv',14,n),ports,p,offset)
            summaries.append(dict(phase=p,windows=n,maxima=maxima,physics=physics,
                                  totals={s:result[s]['totals'] for s in be.SIDES},
                                  vessels={s:result[s]['vessel_budgets'] for s in be.SIDES}))
            offset += n
        need(not cells.read(1) and not faces.read(1),'extra replay rows')
    need(len(summaries)==phases and offset==len(states)-1,'missing phase')
    totals = {}
    for side in be.SIDES:
        t = {key:math.fsum(r['totals'][side][key] for r in summaries)
             for key in summaries[0]['totals'][side]}
        need(t['absolute_fv_residual_j']<=fv.y.LIMITS['fv_contraction_l1_j'] and
             t['absolute_coupled_residual_j']<=be.LIMITS['cumulative_0d_balance_j'],'aggregate energy residual')
        totals[side] = t
    budgets = {s:{name:balance.combine(name,[r['vessels'][s][name] for r in summaries],offset)
                  for name in base.CELLS} for s in be.SIDES}
    return dict(windows=offset,phases=summaries,totals=totals,vessel_budgets=budgets)


def run(root, target, short, prepare):
    manifest = (root/'manifest.json').read_bytes()
    layout = base.layout(base.strict_json(manifest))
    need(all(layout['dom'][i]['config']['blood']['mu']==.004 for i in layout['vessels']), 'viscosity')
    raw = root/'raw'
    states = list(be.state_rows((raw/'accepted_states.csv').read_bytes(),layout))
    need(states[0][0]==(0,0) and states[0][2][0]==states[0][2][1], 'initial states')
    data = (raw/'ports.csv').read_bytes()
    if short:
        need(len(states)==fv.N+1,'short coverage')
        ports = fv.indexed(data,'ports.csv',len(layout['incidence']))
    else:
        c,e = bind(root,manifest)
        need(len(states)==e['accepted_windows']+1 and states[0][1]==c['origin_s']
             and states[-1][1]==c['end_s'],'retained trajectory clock')
        ports = dict(port_rows(data,states,layout))
    if prepare:
        write_input(target,layout,states,ports)
        return
    receipt = audit(target,layout,states,ports,1 if short else base.N)
    if short:
        prior = base.strict_json((root/'qualification.json').read_bytes())
        need(prior['status']=='pass','short baseline did not pass')
        for name in (*fv.HEADERS, 'accepted_states.csv'):
            need(prior['input_sha256'][name]==digest(raw/name),'changed live evidence')
        for name in ('cells.csv','faces.csv'):
            need(digest(target/name)==prior['input_sha256'][name], 'live and replayed flux bytes differ: '+name)
        for s in be.SIDES:
            need(receipt['vessel_budgets'][s]==prior['trajectories'][s]['vessel_budgets'],
                 'live and replayed vessel budgets differ')
            for key,value in receipt['totals'][s].items():
                need(math.isclose(value,prior['trajectories'][s]['totals'][key],abs_tol=1e-12,rel_tol=1e-9),
                     'live and replayed short ledger disagree: '+key)
    else:
        for side,t in receipt['totals'].items():
            balance.verify(receipt['vessel_budgets'][side],e['vessel_storage'][side]['vessels'],t)
            need(abs(t['storage_j']-e['vessel_storage'][side]['storage_delta_j'])<=be.LIMITS['storage_telescoping_j']
                 and abs(t['external_pressure_j']-e['native_fv_pressure_work_j'][side])<=be.LIMITS['interface_l1_j'],
                 'whole-beat storage or work mismatch')
        receipt.update(continuation_sha256=digest(root/'continuation-qualification.json'),
                       energy_sha256=digest(root/'energy-qualification.json'),source_run_id=cont.RUN)
    paired = compare_records(layout,states,ports,1 if short else base.N)
    need(paired==(prior if short else e)['paired_windows'], 'paired window receipt mismatch')
    receipt.update(paired_windows=paired,schema=1,status='pass',scope='short replay control' if short else 'paired whole-beat FV and BE accounting',
                   manifest_sha256=base.sha(manifest),seed_sha256=digest(raw/'seed.chk' if short else root/'source-converged.chk'),
                   flux_sha256={name:digest(target/name) for name in ('cells.csv','faces.csv')})
    output = json.dumps(receipt,sort_keys=True,indent=2,allow_nan=False)
    with (target/'replay-qualification.json').open('x') as f:
        f.write(output+'\n')
    print(receipt['scope'],receipt['windows'],receipt['totals'])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=pathlib.Path)
    parser.add_argument('target',type=pathlib.Path)
    parser.add_argument('--short',action='store_true')
    parser.add_argument('--prepare',action='store_true')
    args = parser.parse_args()
    run(args.root,args.target,args.short,args.prepare)

