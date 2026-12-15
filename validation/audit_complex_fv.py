"""Independent short seven-vessel BE and FV energy reconciliation in SI units."""
import csv
import io
import json
import math
import pathlib
import sys
from collections import defaultdict

import audit_complex_energy as be
import complex_vessel_balance as balance
import audit_complex_periodic as base
import audit_native_fv_junction as y
from audit_complex_continuation import number, integer
from complex_vessel_storage import Storage
from complex_pair import compare_records
from fv_energy_math import cell, energy, pressure

N = 8
HEADERS = {
    'cells.csv': 'window,side,domain,vessel,j,a0,q0,a1,q1,ap,qp,al,ql,ar,qr,ra,rq',
    'faces.csv': 'window,side,domain,vessel,end,node,external,a,p,q',
    'ports.csv': 'window,side,domain,port,p,v,w',
}
need = be.need


def indexed(data, name, per_step, count=N):
    rows = csv.DictReader(io.StringIO(data.decode()), strict=True)
    need(rows.fieldnames == HEADERS[name].split(','), name+' schema')
    result = {}
    for r in rows:
        need(None not in r and None not in r.values(), 'invalid CSV row')
        key = (integer(r.pop('window')), r.pop('side'), integer(r.pop('domain')))
        if name == 'ports.csv':
            key += (integer(r.pop('port')),)
        else:
            key += (r.pop('vessel'), r.pop('end') if name == 'faces.csv' else integer(r.pop('j')))
        need(key not in result, 'duplicate FV row')
        result[key] = {k: (None if k == 'w' and v == '' else number(v)) for k,v in r.items()}
    need(len(result) == 2*count*per_step, 'FV evidence coverage')
    return result


def vessel(key, v, cells, faces, old, new, dt, port_ids, ports, inner, measure):
    i, name = key[-2:]
    vein = v.get('vesselType') == 'vein'
    m = v['M']
    dx = v['L']/m
    ref = math.pi*v['R0']**2
    ratio = v['h0']/v['R0']
    beta = v['E']*(ratio**3/9 if vein else ratio/.75)
    params = (ref, beta, v['Pd'], y.RHO, vein)
    group = [cells[key+(j,)] for j in range(m)]
    ledger = []
    diss = correction = correction_l1 = change = 0.
    for j, x in enumerate(group):
        prefix = f'd{i}/{name}/{j}/'
        a, q = new[prefix+'a'], new[prefix+'q']
        need((x['a0'], x['q0']) == (old[prefix+'a'], old[prefix+'q']), 'wrong native predecessor')
        need(x['ap'] > 0 and a > 0 and abs(x['a1']-a) <= 1e-15+2e-8*max(a,x['a1'])
             and abs(x['q1']-q) <= 1e-13+2e-8*max(abs(q),abs(x['q1'])), 'FV acceptance mismatch')
        if j:
            need((x['al'],x['ql']) == (group[j-1]['ar'],group[j-1]['qr']), 'broken interior face')
        u = x['qp']/x['ap']
        source = y.CF*u
        c = cell(dt,dx,y.RHO,ref,beta,v['Pd'],vein,x['a0'],x['q0'],x['a1'],x['q1'],
                 x['al'],x['ql'],x['ar'],x['qr'],source)
        measure('area_rhs_m2_s',x['ra']-(x['al']-x['ar'])/dx)
        measure('momentum_rhs_m3_s2',x['rq']-((x['ql']-x['qr'])/dx+source))
        measure('area_update_m2',c['area_residual'])
        measure('flow_update_m3_s',c['flow_residual'])
        measure('cell_energy_j',c['energy_residual'])
        diff = dx*(energy(a,q,*params)-energy(x['a1'],x['q1'],*params))
        correction += diff
        correction_l1 += abs(diff)
        change += dx*(energy(a,q,*params)-energy(x['a0'],x['q0'],*params))
        diss -= dt*dx*y.RHO*y.CF*u*u
        ledger.append(c)
    pw = kw = external = 0.
    for end, node, sign, flow, momentum in (
        ('in',v['sn'],1,group[0]['al'],group[0]['ql']),
        ('out',v['tn'],-1,group[-1]['ar'],group[-1]['qr'])):
        f = faces[key+(end,)]
        a, p, q = f['a'], f['p'], f['q']
        need(f['node']==node and f['external']==int(node in port_ids) and a>0 and q==flow,
             'native endpoint binding')
        measure('boundary_pressure_pa',p-pressure(a,ref,beta,v['Pd'],vein))
        r = a/ref
        phi = beta*a/y.RHO*((10/11)*r**10-3*r**(-1.5) if vein else math.sqrt(r)/3)
        measure('boundary_momentum_flux_m4_s2',momentum-q*q/a-phi)
        dv = sign*q*dt
        pw += p*dv
        kw += .5*y.RHO*(q/a)**2*dv
        if node in port_ids:
            port = ports[key[:3]+(port_ids.index(node),)]
            measure('replay_volume_m3',dv-port['v'])
            measure('replay_work_j',p*dv-port['w'])
            external += p*dv
        else:
            need(node==2 and name in y.VESSELS, 'unregistered internal junction')
            inner.append((-sign,dict(axial_flow=q,pressure=p,area=a)))
    boundary = ledger[0]['left']-ledger[-1]['right']
    interior = math.fsum(b['left']-a['right'] for a,b in zip(ledger,ledger[1:]))
    source_work = math.fsum(c['source'] for c in ledger)
    defect = pw+kw-boundary-interior
    source_delta = source_work+diss
    residual = change-(pw+kw-defect-diss+source_delta+correction)
    measure('window_energy_j',residual)
    return dict(storage_j=change, friction_j=diss, pressure_j=pw, external_pressure_j=external,
                kinetic_j=kw, flux_defect_j=defect, source_difference_j=source_delta,
                acceptance_correction_j=correction, absolute_cell_correction_j=correction_l1, residual_j=residual)


def audit(manifest, raw):
    l = base.layout(base.strict_json(manifest))
    need(all(l['dom'][i]['config']['blood']['mu']==.004 for i in l['vessels']), 'viscosity')
    states = list(be.state_rows(raw['accepted_states.csv'],l))
    need(len(states)==N+1 and states[0][0]==(0,0) and states[0][2][0]==states[0][2][1], 'common start')
    cells, faces, ports = (indexed(raw[n],n,count) for n,count in zip(HEADERS,(29,14,len(l['incidence']))))
    results,maxima,physics = reconcile(l,states,cells,faces,ports,1,0)
    return dict(schema=1,status='pass',scope='short seven-vessel diagnostic only',windows=N,
                trajectories=results,maxima=maxima,physical_maxima=physics,
                paired_windows=compare_records(l,states,ports,1),
                manifest_sha256=base.sha(manifest),input_sha256={k:base.sha(v) for k,v in raw.items()})


def reconcile(l, states, cells, faces, ports, phase, offset):
    """Check one contiguous block with globally numbered flux rows."""
    limits = {**y.LIMITS, **be.LIMITS}
    maxima = defaultdict(float)
    physics = dict.fromkeys(base.LIMITS,0.)
    def measure(term,value):
        need(math.isfinite(value) and abs(value)<=limits[term],f'{term} exceeded: {value}')
        maxima[term] = max(maxima[term],abs(value))
    results = {}
    for side,s in enumerate(be.SIDES):
        storage = Storage(l,states[0][2][side])
        total = defaultdict(float)
        budgets = defaultdict(list)
        for local in range(1,len(states)):
            k = offset+local
            _, t0, prev = states[local-1]
            index, t1, now = states[local]
            old,new = prev[side],now[side]
            dt = t1-t0
            need(index==(phase,local) and 0<dt<=.00015+16*math.ulp(t1), 'window order or interval')
            work,volume,press = {},{},{}
            for i,qs in l['ports'].items():
                for j,q in enumerate(qs):
                    row = ports[k,s,i,j]
                    p,v,w = row['p'],row['v'],row['w']
                    need((w is None)==(i in l['nodes']), 'native work provenance')
                    if w is not None:
                        measure('native_work_j', w-p*v)
                    work[q],volume[q],press[q] = (p*v if w is None else w),v,p
            storage.update(new,dt,work)
            rr = dict(new,t1_s=t1)
            for joint, qs in l['groups'].items():
                need(len({press[q] for q in qs})==1, 'interface pressure mismatch')
                rr[joint] = press[qs[0]]
                measure('outer_junction_m3',math.fsum(volume[q] for q in qs))
                measure('interface_work_j',math.fsum(work[q] for q in qs))
            after = base.physical(rr,l,physics,True)
            before = base.physical(dict(old,t1_s=t0),l,physics,False)
            for i,qs in l['ports'].items():
                measure('accepted_inventory_m3',after[i]-before[i]-math.fsum(volume[q] for q in qs))
            zero = defaultdict(float)
            for i,nodes in l['nodes'].items():
                names = l['dom'][i]['ports']
                def mapped(values):
                    return {n:values[q] for n,q in zip(names,l['ports'][i])}
                vals, errors = be.domain_energy(nodes,l['edges'][i],names,be.local(old,i,l),be.local(new,i,l),
                                                t0,t1,mapped(volume),mapped(press))
                for term,value in errors.items():
                    measure(term,value)
                for term,value in vals.items():
                    zero[term] += value
            inner = []
            fv = defaultdict(float)
            for i,vs in l['vessels'].items():
                for name,v in vs.items():
                    terms = vessel((k,s,i,name),v,cells,faces,old,new,dt,l['dom'][i]['ports'],ports,inner,measure)
                    budgets[name].append(balance.window((k,s,i,name),v,faces,old,new,dt,terms,phase,local))
                    for term,value in terms.items():
                        fv[term] += value
                    total['absolute_fv_residual_j'] += abs(terms['residual_j'])
            joint = y.junction(inner,dt)
            total['internal_energy_j'] += joint['inward_energy_j']
            internal_pw = fv['pressure_j']-fv['external_pressure_j']
            internal_kw = -dt*.5*y.RHO*math.fsum(sign*f['axial_flow']**3/f['area']**2 for sign,f in inner)
            measure('window_decomposition_j',joint['inward_energy_j']-internal_pw-internal_kw)
            # External pressure work cancels between the two models. Keep its
            # measured mismatch in the residual, without subtracting it out.
            composite = (zero['storage_delta_j']+fv['storage_j']-zero['active_input_j']
                         +zero['be_dissipation_j']+zero['resistive_dissipation_j']+fv['friction_j']
                         +fv['flux_defect_j']-fv['source_difference_j']-fv['acceptance_correction_j']
                         -(fv['kinetic_j']-internal_kw)-joint['inward_energy_j'])
            measure('step_0d_balance_j', composite)
            total['coupled_residual_j'] += composite
            total['absolute_coupled_residual_j'] += abs(composite)
            for terms in (zero,fv):
                for term,value in terms.items():
                    total[term] += value
        report = storage.report(len(states)-1,limits['storage_telescoping_j'])
        measure('storage_telescoping_j',report['storage_delta_j']-total['storage_j'])
        measure('fv_contraction_l1_j',total['absolute_fv_residual_j'])
        measure('cumulative_0d_balance_j',total['absolute_coupled_residual_j'])
        need(total['friction_j']>0 and total['resistive_dissipation_j']>0, 'trivial transport')
        vessels = {name:balance.combine(name,rows,len(states)-1) for name,rows in budgets.items()}
        balance.verify(vessels,report['vessels'],total)
        results[s] = dict(totals=total,storage=report,vessel_budgets=vessels)
    need(all(physics[k]<=v for k,v in base.LIMITS.items()), 'physical state laws')
    return results,maxima,physics


def faults(manifest, raw):
    cases = [('cells.csv','ql','1'),('cells.csv','a0','0'),('cells.csv','qp','1'),
             ('faces.csv','node','99'),('faces.csv','p','1'),('ports.csv','v','1')]
    for name,column,value in cases:
        rows = list(csv.reader(io.StringIO(raw[name].decode())))
        rows[1][rows[0].index(column)] = value
        out = io.StringIO()
        csv.writer(out).writerows(rows)
        try:
            audit(manifest,{**raw,name:out.getvalue().encode()})
        except (ValueError,KeyError,OverflowError):
            continue
        raise AssertionError('corrupt evidence accepted: '+column)
    # Transfer equal and opposite volume between two vessels in domain 5.
    # A domain-only check cannot see this damage. Keep each cell inside
    # the endpoint parity tolerance and require the local check to fail.
    rows = list(csv.reader(io.StringIO(raw['accepted_states.csv'].decode())))
    network = base.strict_json(manifest)['domains'][5]['config']['network']
    for name,sign in (('aorta',1),('artery1',-1)):
        length = next(x['L'] for x in network if x['label']==name)
        for j in range(base.CELLS[name]):
            column = rows[0].index(f'full/d5/{name}/{j}/a')
            rows[-1][column] = str(float(rows[-1][column])+sign*1.2*balance.VOLUME/length)
    out = io.StringIO()
    csv.writer(out).writerows(rows)
    try:
        audit(manifest,{**raw,'accepted_states.csv':out.getvalue().encode()})
    except ValueError as exc:
        need('local volume residual' in str(exc),'damage rejected by unexpected check: '+str(exc))
    else:
        raise AssertionError('compensating vessel errors accepted')
    return len(cases)+1


if __name__ == '__main__':
    path, directory, target = map(pathlib.Path,sys.argv[1:])
    manifest = path.read_bytes()
    data = {k:(directory/k).read_bytes() for k in (*HEADERS,'accepted_states.csv')}
    receipt = audit(manifest,data)
    receipt['fault_injections_rejected'] = faults(manifest,data)
    output = json.dumps(receipt,indent=2,sort_keys=True,allow_nan=False)
    with target.open('x') as stream:
        stream.write(output+'\n')
    print(output)

