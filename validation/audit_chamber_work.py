"""Extract chamber PV traces and reconcile signed work on accepted BE windows."""
import argparse
import csv
import io
import json
import math
from pathlib import Path

import audit_complex_periodic as base
import audit_complex_energy as be
from audit_complex_continuation import HEAD, RUN, need

HEADER = ('trajectory','chamber','phase','window','time_s','elapsed_s',
          'pressure_pa','volume_m3','pressure_mmhg','volume_ml',
          'inflow_m3_s','outflow_m3_s','work_out_be_j','work_out_trapezoid_j')
TERMS = ('work_out_be_j','work_out_trapezoid_j','flow_work_out_j','active_input_j',
         'be_dissipation_j','inlet_volume_m3','outlet_volume_m3')


def window(p0,p1,v0,v1,e0,e1,rest,dt,qi,qo):
    """All values in SI. Positive work leaves the chamber."""
    need(all(math.isfinite(x) for x in (p0,p1,v0,v1,e0,e1,rest,dt,qi,qo))
         and min(dt,v0,v1,e0,e1)>0,'invalid chamber endpoint')
    x,y = v0-rest,v1-rest
    need(max(abs(p0-e0*x),abs(p1-e1*y))<=base.LIMITS['node_pressure_pa'],
         'chamber pressure law mismatch')
    dv = v1-v0
    need(abs(dv-dt*(qi-qo))<=be.LIMITS['node_mass_m3'],'chamber flow imbalance')
    work = -p1*dv
    flow = p1*dt*(qo-qi)
    active = .5*(e1-e0)*x*x
    loss = .5*e1*dv*dv
    du = .5*(e1*y*y-e0*x*x)
    error = max(abs(work-flow),abs(work-(active-loss-du)))
    need(math.isfinite(error) and error<=be.LIMITS['storage_identity_j'],'chamber work mismatch')
    return (work,-.5*(p0+p1)*dv,flow,active,loss,dt*qi,dt*qo),error


def channels(layout):
    for i,nodes in layout['nodes'].items():
        for name,m in nodes.items():
            if m['type']!='Chamber':
                continue
            edges = layout['edges'][i]
            incoming = [n for n,e in edges.items() if e['to']==name]
            outgoing = [n for n,e in edges.items() if e['from']==name]
            need(len(incoming)==len(outgoing)==1,'unsupported chamber incidence')
            yield i,name,m,incoming[0],outgoing[0]


def chamber(rows,side,i,name,m,inlet,outlet,writer):
    prefix = f'd{i}/'
    start = rows[0][1]
    pieces = []
    peak = 0.
    pressures,volumes = [],[]
    for (phase,k),t,states in rows:
        state = states[side]
        p,v = state[prefix+name+'/p'],state[prefix+name+'/v']
        e = be.elastance(m,t)
        rest = m['V0']*be.ML
        if not volumes:
            first = .5*e*(v-rest)**2
            extra = ('',)*4
        else:
            qi,qo = state[prefix+inlet+'/q'],state[prefix+outlet+'/q']
            terms,err = window(pressures[-1],p,volumes[-1],v,prev_e,e,rest,t-prev_t,qi,qo)
            peak = max(peak,err)
            pieces.append(terms)
            extra = (qi,qo,*terms[:2])
        writer.writerow((be.SIDES[side],name,phase,k,t,t-start,p,v,p/base.PA,v/be.ML,*extra))
        pressures.append(p)
        volumes.append(v)
        prev_t,prev_e = t,e
    r = dict(zip(TERMS,map(math.fsum,zip(*pieces))))
    du = .5*e*(v-rest)**2-first
    work = r['work_out_be_j']
    balance = max(abs(work-r['flow_work_out_j']),
                  abs(work-r['active_input_j']+r['be_dissipation_j']+du))
    need(balance<=be.LIMITS['cumulative_0d_balance_j'],'integrated chamber work mismatch')
    r.update(inlet=inlet,outlet=outlet,storage_change_j=du,
             max_step_error_j=peak,integrated_error_j=balance,
             pressure_min_pa=min(pressures),pressure_max_pa=max(pressures),
             volume_min_m3=min(volumes),volume_max_m3=max(volumes),
             volume_excursion_m3=max(volumes)-min(volumes),
             end_minus_start_m3=v-volumes[0],end_minus_start_pa=p-pressures[0])
    return r


def extract(manifest,data,receipt,short,energy=None):
    q = base.strict_json(receipt)
    need(q['status']=='pass' and q['schema']==1 and q['manifest_sha256']==base.sha(manifest)
         and q['input_sha256']['accepted_states.csv']==base.sha(data),'unbound accepted states')
    layout = base.layout(base.strict_json(manifest))
    rows = list(be.state_rows(data,layout))
    count = len(rows)-1
    need(count>0 and rows[0][0]==(0,0) and rows[0][2][0]==rows[0][2][1],'initial state mismatch')
    origin,end = rows[0][1],rows[-1][1]
    if short:
        need(count==q['windows']==8,'wrong short coverage')
    else:
        need(q['source_run_id']==RUN and q['source_head_sha']==HEAD and
             count==q['windows']['accepted_windows'] and origin==q['origin_s']
             and end==q['end_s']==origin+base.T,'wrong retained beat')
    p,w,previous = 1,0,origin
    for (phase,k),t,_ in rows[1:]:
        if phase!=p:
            need(not short and w>0 and phase==p+1 and
                 base.clock_equal(previous,origin+base.T*(p/base.N)),'wrong phase boundary')
            p,w = phase,0
        need(k==w+1 and t>previous,'wrong window order')
        previous,w = t,k
    need(p==(1 if short else base.N),'incomplete phases')
    out = io.StringIO()
    writer = csv.writer(out,lineterminator='\n')
    writer.writerow(HEADER)
    reports = {}
    for side,s in enumerate(be.SIDES):
        reports[s] = {n:chamber(rows,side,i,n,m,inc,ext,writer)
                      for i,n,m,inc,ext in channels(layout)}
    if not short:
        need(energy is not None,'missing energy receipt')
        e = base.strict_json(energy)
        need(e['status']=='pass' and e['schema']==1 and e['accepted_windows']==count
             and e['continuation_receipt_sha256']==base.sha(receipt)
             and e['input_sha256']['accepted_states.csv']==base.sha(data)
             and e['manifest_sha256']==base.sha(manifest),'energy receipt mismatch')
    for side in be.SIDES:
        expected = (q['trajectories'][side]['totals']['active_input_j'] if short else
                    math.fsum(d['active_input_j'] for d in e['domain_totals'][side].values()))
        actual = math.fsum(d['active_input_j'] for d in reports[side].values())
        need(abs(expected-actual)<=be.LIMITS['cumulative_0d_balance_j'],'network activation mismatch')
    trace = out.getvalue().encode()
    return trace,dict(schema=1,status='pass',scope='short interval' if short else 'retained whole beat',
                      windows=count,start_s=origin,end_s=end,trajectories=reports,
                      manifest_sha256=base.sha(manifest),accepted_states_sha256=base.sha(data),
                      qualification_sha256=base.sha(receipt),energy_sha256=None if short else base.sha(energy),
                      trace_sha256=base.sha(trace))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root',type=Path)
    parser.add_argument('--short',action='store_true')
    args = parser.parse_args()
    root = args.root
    q = 'qualification.json' if args.short else 'continuation-qualification.json'
    energy = None if args.short else (root/'energy-qualification.json').read_bytes()
    trace,summary = extract((root/'manifest.json').read_bytes(),
                            (root/'raw/accepted_states.csv').read_bytes(),(root/q).read_bytes(),args.short,energy)
    target = root/'chamber-work'
    output = json.dumps(summary,indent=2,sort_keys=True,allow_nan=False)
    target.mkdir()
    (target/'pressure-volume.csv').write_bytes(trace)
    (target/'summary.json').write_text(output+'\n',encoding='utf-8')
    print(summary['scope'],summary['windows'],'windows',summary['trace_sha256'])
