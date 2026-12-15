#!/usr/bin/env python3
"""VAL-10c4b1: independently audit every accepted 0D BE energy window.

The accepted states, native signed exchanges and native 1D pressure work
are read from the same continuation trajectory. No solver execution,
production energy receipt, or FV flux reconstruction is used. This
qualifies the lumped energy and interface work, not a full FV energy law.
"""
import argparse
import csv
import io
import json
import math
import pathlib
from itertools import groupby
from complex_vessel_storage import Storage
from complex_pair import PairComparison
import audit_complex_periodic as base
import audit_complex_continuation as cont

PA=base.PA
ML=1e-6
SIDES=('full','reduced')
TERMS=('storage_delta_j','active_input_j','be_dissipation_j','resistive_dissipation_j','port_work_j','energy_residual_j')
LIMITS={'step_0d_balance_j':2e-9,'cumulative_0d_balance_j':2e-7,
        'storage_identity_j':5e-10,'branch_work_j':5e-10,
        'interface_work_j':5e-11,'interface_l1_j':2e-8,
        'node_mass_m3':2e-15,'port_exchange_m3':2e-15,
        'native_work_j':2e-12,'state_volume_m3':2e-15,
        'storage_telescoping_j':2e-8}
FILES=('accepted_states.csv','windows.csv','ports.csv','domains.csv','full.csv','reduced.csv')

def need(ok,msg):
    if not ok:raise ValueError(msg)

def elastance(m,t):
    k=m['type']
    if k=='C':e=1./m['C']
    else:
        need(k=='Chamber','unsupported storage law')
        e=m['Ep']+m['Ea']*base.activation(t,m['activation'])
    e*=PA/ML
    need(math.isfinite(e) and e>0.,'invalid active/passive elastance')
    return e

def storage_energy(nodes,values,t):
    u=[]
    for n,m in nodes.items():
        if m['type'] in ('C','Chamber'):
            x=values[n+'/v']-m['V0']*ML
            u.append(.5*elastance(m,t)*x*x)
    return math.fsum(u)

def domain_energy(nodes,edges,port_names,old,new,t0,t1,exchange,pressure):
    """All state/port values in SI; pressure boundaries and ideal R/valves."""
    h=t1-t0
    need(math.isfinite(h) and h>0 and set(exchange)==set(pressure)==set(port_names),'invalid BE window or port layout')
    need(all(math.isfinite(x) for d in (old,new,exchange,pressure) for x in d.values()),'nonfinite energy input')
    out=dict.fromkeys(nodes,0.)
    loss=[];branch_errors=[]
    for n,m in edges.items():
        need(m['type'] in ('R','Valve') and m['R']>0,'unsupported branch')
        a,b=m['from'],m['to'];q=new[n+'/q'];dp=new[a+'/p']-new[b+'/p']
        R=m['R']*PA/ML
        if m['type']=='Valve':need(q>=-1e-16,'negative ideal-valve flow')
        # The tiny sign allowance is only the established native-flow guard;
        # resistive dissipation is nonnegative and the actual dp*q is audited.
        out[a]+=q;out[b]-=q
        loss.append(h*R*q*q);branch_errors.append(abs(h*dp*q-loss[-1]))
    delta=[];active=[];be=[];storage_errors=[];node_errors=[];port_errors=[]
    for n,m in nodes.items():
        v0=old[n+'/v'];v1=new[n+'/v'];p=new[n+'/p'];k=m['type']
        need(v0>=0 and v1>=0,'negative lumped storage')
        if k in ('C','Chamber'):
            E0,E1=elastance(m,t0),elastance(m,t1)
            x,y=v0-m['V0']*ML,v1-m['V0']*ML
            du=.5*(E1*y*y-E0*x*x)
            act=.5*(E1-E0)*x*x
            diss=.5*E1*(v1-v0)**2
            delta.append(du);active.append(act);be.append(diss)
            storage_errors.append(abs(du-act+diss-p*(v1-v0)))
            node_errors.append(abs(v1-v0+h*out[n]))
        elif k=='Junction':
            need(abs(v0)<=1e-15 and abs(v1)<=1e-15,'massless node stores volume')
            node_errors.append(abs(h*out[n]))
        else:
            need(k=='Pressure' and n in exchange and abs(v0)<=1e-15 and abs(v1)<=1e-15,
                 'unregistered external pressure reservoir')
            need(abs(p-pressure[n])<=base.LIMITS['port_pressure_pa'],'actual port pressure mismatch')
            port_errors.append(abs(exchange[n]-h*out[n]))
    W=math.fsum(pressure[n]*exchange[n] for n in port_names)
    dU,A,B,R=map(math.fsum,(delta,active,be,loss))
    result=dict(zip(TERMS,(dU,A,B,R,W,dU-A+B+R-W)))
    errs={'step_0d_balance_j':abs(result['energy_residual_j']),
          'storage_identity_j':max(storage_errors,default=0.),
          'branch_work_j':max(branch_errors,default=0.),
          'node_mass_m3':max(node_errors,default=0.),
          'port_exchange_m3':max(port_errors,default=0.)}
    need(all(math.isfinite(x) for x in (*result.values(),*errs.values())) and B>=0 and R>=0,'invalid energy reconstruction')
    return result,errs

def state_rows(raw,l):
    rd=csv.DictReader(io.StringIO(raw.decode('utf-8'),newline=''),strict=True)
    header=rd.fieldnames or []
    expect={'phase','window','t_s'}|{s+'/'+k for s in SIDES for k in l['states']}
    need(len(header)==len(set(header)) and set(header)==expect,'accepted endpoint state schema')
    for row in rd:
        need(None not in row and None not in row.values(),'ragged accepted state row')
        phase,window=cont.integer(row['phase']),cont.integer(row['window'])
        t=cont.number(row['t_s'])
        yield (phase,window),t,[{k:cont.number(row[s+'/'+k]) for k in l['states']} for s in SIDES]

def local(values,i,l):
    prefix=f'd{i}/'
    names={n+'/p' for n in l['nodes'][i]}|{n+'/v' for n in l['nodes'][i]}|{n+'/q' for n in l['edges'][i]}
    return {k:values[prefix+k] for k in names}

def audit(manifest,raw,continuation):
    need(set(raw)==set(FILES),'missing energy evidence')
    q=base.strict_json(continuation)
    need(q['status']=='pass' and q['schema']==1 and q['manifest_sha256']==base.sha(manifest),
         'continuation receipt is not a matching pass')
    need(all(q['input_sha256'].get(k)==base.sha(v) for k,v in raw.items()),'continuation/raw evidence hash mismatch')
    l=base.layout(base.strict_json(manifest))
    phases=[cont.phase_rows(raw[s+'.csv'],l) for s in SIDES]
    need(all(len(x)==base.N+1 for x in phases),'missing complete phase history')
    states=iter(state_rows(raw['accepted_states.csv'],l));initial=next(states,None)
    need(initial is not None and initial[0]==(0,0) and initial[1]==q['origin_s'],'initial accepted state clock')
    first=initial[2];old=first;t=initial[1]
    for side in range(2):
        need(all(first[side][k]==phases[side][0][k] for k in l['states']),'initial state not linked')
    need(first[0]==first[1],'initial full/reduced state differs')
    vessels=[Storage(l,x) for x in first]
    pair=PairComparison(l,t)
    def key(x):return cont.integer(x['phase']),cont.integer(x['window'])
    portgroups=iter(groupby(cont.records(raw['ports.csv'],cont.PORT_HEADER),key))
    domaingroups=iter(groupby(cont.records(raw['domains.csv'],cont.DOMAIN_HEADER),key))
    maxima=dict.fromkeys(LIMITS,0.);physical_max=dict.fromkeys(base.LIMITS,0.)
    totals=[{i:dict.fromkeys(TERMS,0.) for i in l['nodes']} for _ in SIDES]
    interface=[dict.fromkeys(l['groups'],0.) for _ in SIDES]
    fv_work=[0.,0.];lumped_work=[0.,0.];count=0;finished=0
    def measure(k,x):
        need(math.isfinite(x),'nonfinite energy residual')
        maxima[k]=max(maxima[k],abs(x))
    for step in cont.records(raw['windows.csv'],cont.STEP_HEADER):
        k=key(step);t0,t1=cont.number(step['t0_s']),cont.number(step['t1_s'])
        need(t0==t and t1>t0,'accepted state history clock')
        nxt=next(states,None)
        need(nxt is not None and nxt[0]==k and nxt[1]==t1,'missing or relabelled native accepted state')
        current=nxt[2];count+=1
        pg=next(portgroups,None);dg=next(domaingroups,None)
        need(pg is not None and dg is not None and pg[0]==dg[0]==k,'unmatched raw window receipt')
        exchange=[{},{}];pressure=[{},{}];work=[{},{}]
        for r in pg[1]:
            i,j=cont.integer(r['domain']),cont.integer(r['port'])
            need(i in l['ports'] and j<len(l['ports'][i]),'unknown energy port')
            port=l['ports'][i][j]
            need(port not in exchange[0] and r['junction']==l['incidence'][port][2:],'duplicate/relabelled energy port')
            for side,s in enumerate(SIDES):
                p=cont.number(r['p_'+s+'_pa']);v=cont.number(r['v_'+s+'_m3'])
                pressure[side][port]=p;exchange[side][port]=v
                if i in l['vessels']:
                    W=cont.number(r['work_'+s+'_j']);measure('native_work_j',W-p*v)
                    fv_work[side]+=W
                else:
                    need(r['work_'+s+'_j']=='','fabricated native 0D work')
                    W=p*v;lumped_work[side]+=W
                work[side][port]=W
        need(all(set(x)==set(l['incidence']) for x in exchange),'incomplete pressure/volume evidence')
        pair.add(k,t0,t1,current,pressure,exchange)
        volume_ledger={}
        for r in dg[1]:
            i=cont.integer(r['domain'])
            need(i in l['ports'] and i not in volume_ledger,'duplicate or unknown state domain')
            need(cont.integer(r['substeps_full'])==cont.integer(r['substeps_reduced'])==1,'not one native BE/FV update')
            need(all(cont.number(r['external_'+s+'_m3'])==0. for s in SIDES),'unregistered external supply')
            volume_ledger[i]=r
        need(set(volume_ledger)==set(l['ports']),'incomplete domain volume ledger')
        for side,s in enumerate(SIDES):
            vessels[side].update(current[side],t1-t0,work[side])
            for joint,qs in l['groups'].items():
                need(all(pressure[side][x]==pressure[side][qs[0]] for x in qs),'junction pressure not shared')
                mismatch=math.fsum(work[side][x] for x in qs)
                measure('interface_work_j',mismatch)
                interface[side][joint]+=abs(mismatch)
                measure('interface_l1_j',interface[side][joint])
            # Physical state quantities at all accepted endpoints, not only
            # at the 40 sampled phases, bind actual storage and pressure laws.
            rr=dict(current[side],t1_s=t1)
            for joint,qs in l['groups'].items():rr[joint]=pressure[side][qs[0]]
            after=base.physical(rr,l,physical_max,True)
            before=base.physical(dict(old[side],t1_s=t0),l,physical_max,False)
            for i,r in volume_ledger.items():
                measure('state_volume_m3',before[i]-cont.number(r['volume_'+s+'_before_m3']))
                measure('state_volume_m3',after[i]-cont.number(r['volume_'+s+'_after_m3']))
            for i,nodes in l['nodes'].items():
                names=l['dom'][i]['ports']
                pp={n:pressure[side][port] for n,port in zip(names,l['ports'][i])}
                vv={n:exchange[side][port] for n,port in zip(names,l['ports'][i])}
                vals,errs=domain_energy(nodes,l['edges'][i],names,local(old[side],i,l),local(current[side],i,l),t0,t1,vv,pp)
                for a,b in errs.items():measure(a,b)
                for a,b in vals.items():totals[side][i][a]+=b
                measure('cumulative_0d_balance_j',totals[side][i]['energy_residual_j'])
            measure('cumulative_0d_balance_j',math.fsum(x['energy_residual_j'] for x in totals[side].values()))
        p=k[0]
        need(1<=p<=base.N,'unknown phase')
        if t1==phases[0][p]['t1_s']:
            need(p==finished+1,'phase endpoint order')
            for side in range(2):
                need(phases[side][p]['t1_s']==t1 and
                     all(current[side][x]==phases[side][p][x] for x in l['states']),
                     'accepted physical state not linked to sampled phase')
            finished=p
        t=t1;old=current
    need(next(states,None) is None and next(portgroups,None) is None and next(domaingroups,None) is None,'extra raw energy records')
    need(count==q['windows']['accepted_windows'] and finished==base.N and t==q['end_s'],'incomplete whole-beat energy coverage')
    for side in range(2):
        for i,nodes in l['nodes'].items():
            du=storage_energy(nodes,local(old[side],i,l),t)-storage_energy(nodes,local(first[side],i,l),initial[1])
            measure('storage_telescoping_j',du-totals[side][i]['storage_delta_j'])
        measure('interface_l1_j',abs(fv_work[side]+lumped_work[side]))
    storage={}
    for side,s in enumerate(SIDES):
        report=vessels[side].report(count,LIMITS['storage_telescoping_j'])
        measure('storage_identity_j',report['max_cell_gradient_error_j'])
        measure('interface_l1_j',report['external_pressure_work_j']-fv_work[side])
        report['coupled_storage_delta_j']=report['storage_delta_j']+math.fsum(
            x['storage_delta_j'] for x in totals[side].values())
        storage[s]=report
    need(all(maxima[k]<=v for k,v in LIMITS.items()),'BE energy/pressure-work limits: '+str(maxima))
    need(all(physical_max[k]<=v for k,v in base.LIMITS.items()),'per-window physical laws: '+str(physical_max))
    return dict(schema=1,status='pass',vessel_storage=storage,
                paired_windows=pair.report(count,base.N,q['end_s']),scope='actual every-window 1D storage, 0D backward-Euler energy and coupled held-pressure work; no complete FV discrete energy or clinical qualification',
                accepted_windows=count,manifest_sha256=base.sha(manifest),continuation_receipt_sha256=base.sha(continuation),
                limits=LIMITS,maxima=maxima,physical_maxima=physical_max,
                domain_totals={s:totals[i] for i,s in enumerate(SIDES)},
                interface_work_l1_j={s:interface[i] for i,s in enumerate(SIDES)},
                native_fv_pressure_work_j=dict(zip(SIDES,fv_work)),lumped_port_work_j=dict(zip(SIDES,lumped_work)),
                input_sha256={k:base.sha(v) for k,v in raw.items()})

def self_test():
    # Independent manufactured three-node R/C/R and active chamber fixtures.
    edges={'in':{'type':'Valve','from':'src','to':'S','R':1.},
           'out':{'type':'R','from':'S','to':'sink','R':2.}}
    count=0;maxres=0.
    for typ in ('C','Chamber'):
        for t0,h in ((0.,.001),(.12,.01),(.47,.002),(.79,.01)):
            for qin,qout in ((5.,2.),(0.,-2.),(1.,4.)):
                m={'type':typ,'V0':20.,'C':.5,'Ep':.15,'Ea':1.5,'activation':'liang_ventricle'}
                nodes={'src':{'type':'Pressure'},'S':m,'sink':{'type':'Pressure'}}
                v1=25.*ML;v0=v1-h*(qin-qout)*ML
                p=elastance(m,t0+h)*(v1-20.*ML)
                p0=elastance(m,t0)*(v0-20.*ML)
                psrc=p+PA*qin if qin else p-PA;psink=p-2.*PA*qout
                old={'src/p':psrc,'src/v':0.,'S/p':p0,'S/v':v0,'sink/p':psink,'sink/v':0.,'in/q':0.,'out/q':0.}
                new={'src/p':psrc,'src/v':0.,'S/p':p,'S/v':v1,'sink/p':psink,'sink/v':0.,'in/q':qin*ML,'out/q':qout*ML}
                x={'src':h*qin*ML,'sink':-h*qout*ML};press={'src':psrc,'sink':psink}
                r,e=domain_energy(nodes,edges,('src','sink'),old,new,t0,t0+h,x,press)
                need(max(e.values())<1e-15 and r['be_dissipation_j']>=0 and r['resistive_dissipation_j']>=0,'manufactured energy identity')
                maxres=max(maxres,abs(r['energy_residual_j']));count+=1
                bad=dict(new,**{'in/q':new['in/q']+1e-5})
                _,err=domain_energy(nodes,edges,('src','sink'),old,bad,t0,t0+h,x,press)
                need(err['node_mass_m3']>LIMITS['node_mass_m3'] and err['port_exchange_m3']>LIMITS['port_exchange_m3'],'corrupt branch flow accepted')
                bad=dict(new,**{'S/v':new['S/v']+1e-6})
                _,err=domain_energy(nodes,edges,('src','sink'),old,bad,t0,t0+h,x,press)
                need(err['node_mass_m3']>LIMITS['node_mass_m3'],'corrupt volume accepted')
    print(f'BE energy positive fixtures={count}; rejected branch/volume controls={2*count}; max analytic residual={maxres:.8g} J')

def faults(manifest,raw,continuation):
    # Update only the changed member's receipt hash: corruption must fail
    # physics/schema checks, not merely the initial SHA binding.
    def change(column,value):
        source=raw['accepted_states.csv'];lines=source.splitlines(keepends=True)
        h=next(csv.reader([lines[0].decode()]));r=next(csv.reader([lines[2].decode()]))
        r[h.index(column)]=value
        out=io.StringIO();csv.writer(out,lineterminator='\n').writerow(r);lines[2]=out.getvalue().encode()
        return b''.join(lines)
    l=base.layout(base.strict_json(manifest))
    i=next(iter(l['nodes']));n=next(n for n,m in l['nodes'][i].items() if m['type'] in ('C','Chamber'))
    branch=next(iter(l['edges'][i]))
    trials=[change('full/d'+str(i)+'/'+n+'/v','nan'),
            change('full/d'+str(i)+'/'+n+'/v','1'),
            change('full/d'+str(i)+'/'+branch+'/q','1'),
            b'\n'.join(raw['accepted_states.csv'].splitlines()[:-1])+b'\n']
    # First interior endpoint becomes the next accepted predecessor.
    i=next(iter(l['vessels']))
    key=f'd{i}/'+next(iter(l['vessels'][i]))+'/0/'
    trials.extend([change('full/'+key+'a','0'),change('reduced/'+key+'q','1')])
    for data in trials:
        bad=dict(raw,**{'accepted_states.csv':data})
        q=base.strict_json(continuation);q['input_sha256']['accepted_states.csv']=base.sha(data)
        try:audit(manifest,bad,json.dumps(q,allow_nan=False).encode())
        except (ValueError,KeyError,IndexError,TypeError,OverflowError):continue
        raise AssertionError('damaged accepted energy evidence passed')
    return len(trials)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true');p.add_argument('--manifest',type=pathlib.Path)
    p.add_argument('--raw',type=pathlib.Path);p.add_argument('--continuation',type=pathlib.Path)
    p.add_argument('--receipt',type=pathlib.Path);a=p.parse_args()
    if a.self_test:self_test()
    else:
        need(all(x is not None for x in (a.manifest,a.raw,a.continuation,a.receipt)),'manifest, raw, continuation and receipt required')
        need(not a.receipt.exists() and not a.receipt.is_symlink(),'new energy receipt required')
        manifest=a.manifest.read_bytes();continuation=a.continuation.read_bytes()
        raw={k:(a.raw/k).read_bytes() for k in FILES}
        r=audit(manifest,raw,continuation);r['fault_injections_rejected']=faults(manifest,raw,continuation)
        with a.receipt.open('x',encoding='utf-8') as f:json.dump(r,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
        print(json.dumps(r,sort_keys=True,indent=2,allow_nan=False))

