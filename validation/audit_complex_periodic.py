#!/usr/bin/env python3
"""Independent sampled full-field periodic acceptance, without solver imports.

The history has endpoint physical states and phase-bin mean inward port flow.
Reconstruct phase-bin inventory, ideal valve and chamber pressure laws,
actual sampled periodic convergence and systemic/pulmonary net transport.
This is not an independent native substep or full discrete energy ledger.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib

PA=133.322387415
T=.8
N=40
REL=1e-3
PABS=.01*PA
QABS=1e-9
CELLS={'aorta':3,'artery1':4,'artery2':5,'vein1':4,'vein2':5,'pulmArtery':4,'pulmVein':4}
LIMITS={'global_m3':1e-9,'domain_bin_m3':1e-11,'junction_bin_mean_m3_s':1e-10,
        'native_volume_m3':2e-15,'node_pressure_pa':1e-8*PA,'branch_flow_m3_s':1e-13,
        'port_pressure_pa':1e-8*PA,'massless_volume_m3':1e-15,'external_m3':0.}
SITES={'systemic_out':('aorta','sn',1),'region1_in':('artery1','tn',-1),
       'region2_in':('artery2','tn',-1),'region1_return':('vein1','tn',-1),
       'region2_return':('vein2','tn',-1),'pulmonary_out':('pulmArtery','sn',1),
       'pulmonary_distal':('pulmArtery','tn',-1),'pulmonary_venous_in':('pulmVein','sn',1),
       'pulmonary_return':('pulmVein','tn',-1)}
RAW_NAMES=('preparation/history.csv','preparation/beats.csv','full/history.csv','full/beats.csv',
           'full-start.chk','full-converged.chk')

def need(ok,msg):
    if not ok:raise ValueError(msg)

def sha(data):
    return hashlib.sha256(data).hexdigest()

def strict_json(raw):
    def unique(pairs):
        d={}
        for k,v in pairs:
            need(k not in d,'duplicate JSON key');d[k]=v
        return d
    def reject(x):raise ValueError('nonfinite JSON '+x)
    return json.loads(raw,object_pairs_hook=unique,parse_constant=reject)

def rows(raw,expected):
    r=csv.DictReader(io.StringIO(raw.decode('utf-8'),newline=''),strict=True)
    header=r.fieldnames or []
    need(len(header)==len(set(header)) and set(header)==set(expected),'CSV channel identity')
    out=[]
    for x in r:
        need(None not in x and None not in x.values() and all(v!='' for v in x.values()),'malformed CSV row')
        try:d={k:float(v) for k,v in x.items()}
        except (TypeError,ValueError) as e:raise ValueError('invalid CSV value') from e
        need(all(math.isfinite(v) for v in d.values()),'nonfinite CSV value')
        out.append(d)
    need(bool(out),'empty history')
    return out

def activation(t,kind):
    x=t%T;tv=.714*(-.33*T*T+.69*T+.029);ta=.6*tv
    tau=(30.2*math.exp(-75./81.2)+31.4)*.001
    if kind=='liang_atrium':
        age=(x-(T-ta-.05))%T
        return .5*(1-math.cos(math.pi*age/ta)) if age<2*ta else 0.
    need(kind=='liang_ventricle','unsupported chamber activation')
    if x<=tv:
        return .5*(1-math.cos(math.pi*x/tv))+math.exp(-(T-tv)/tau)*math.cos(math.pi*x/(2*tv))
    return math.exp(-(x-tv)/tau)

def layout(doc):
    dom=doc['domains'];joints=doc['junctions'];settings=doc['settings']
    need(doc['version']==1 and settings['hr']==75 and len(dom)==len(joints)==10,'registered graph')
    need(settings['integrator']=='backward_euler','unexpected 0D integration')
    tol={};states=set();nodes={};edges={};vessels={};by_vessel={};storage={};ports={};chambers={}
    def put(name,v,state=False):
        need(name not in tol,'duplicate channel '+name);tol[name]=v
        if state:states.add(name)
    for j in joints:put('p/'+j['name'],PABS)
    for i,d in enumerate(dom):
        prefix=f'd{i}/';storage[i]=[];ports[i]=[]
        for p,_ in enumerate(d['ports']):
            key=f'q/d{i}/p{p}';ports[i].append(key);put(key,QABS)
        if d['dimension']=='0d':
            ns={};es={}
            for m in d['config']['modules']:
                name=m['name'];kind=m['type']
                need(name not in ns and name not in es,'duplicate native object')
                if kind in ('C','Chamber','Pressure','Junction'):
                    ns[name]=m;put(prefix+name+'/p',PABS,True);put(prefix+name+'/v',5e-9,True)
                    if kind in ('C','Chamber'):
                        storage[i].append((prefix+name+'/v',1.))
                        if kind=='Chamber':
                            need(name not in chambers,'duplicate chamber')
                            chambers[name]=prefix+name+'/v'
                elif kind in ('R','Valve'):
                    need(m['R']>0,'nonpositive branch resistance')
                    es[name]=m;put(prefix+name+'/q',1e-8,True)
                else:raise ValueError('unsupported lumped state')
            need({n for n,m in ns.items() if m['type']=='Pressure'}==set(d['ports'])
                 and all(m['from'] in ns and m['to'] in ns for m in es.values()),'closed native port/branch layout')
            nodes[i]=ns;edges[i]=es;put(prefix+'external',1e-15,True)
        else:
            need(d['dimension']=='1d','unsupported domain')
            vs={}
            for v in d['config']['network']:
                name=v['label'];m=v['M']
                need(name not in by_vessel and CELLS.get(name)==m and v['L']>0,'registered elastic mesh')
                vs[name]=v;by_vessel[name]=(i,v)
                for k in range(m):
                    cell=prefix+name+'/'+str(k)+'/'
                    put(cell+'a',1e-9,True);put(cell+'q',1e-9,True)
                    storage[i].append((cell+'a',v['L']/m))
            vessels[i]=vs;put(prefix+'native_volume',1e-9,True)
        need(bool(storage[i]),'unaccounted domain storage')
    need(set(by_vessel)==set(CELLS) and set(chambers)=={'LA','LV','RA','RV'},'incomplete native graph')
    incidence={}
    groups={}
    for j in joints:
        key='p/'+j['name'];groups[key]=[]
        for p in j['ports']:
            i,k=p['model'],p['port'];need(i in ports and type(k) is int and 0<=k<len(ports[i]),'invalid junction port')
            q=ports[i][k];need(q not in incidence,'duplicate junction port');incidence[q]=key;groups[key].append(q)
        need(len(groups[key])>=2,'unconnected junction')
    need(set(incidence)=={q for x in ports.values() for q in x},'missing interface connection')
    site_cols={}
    for name,(vessel,end,sgn) in SITES.items():
        i,v=by_vessel[vessel];need(v[end] in dom[i]['ports'],'missing native observation port')
        site_cols[name]=(ports[i][dom[i]['ports'].index(v[end])],sgn)
    return dict(tol=tol,states=states,nodes=nodes,edges=edges,vessels=vessels,storage=storage,
                ports=ports,incidence=incidence,groups=groups,chambers=chambers,sites=site_cols,dom=dom)

def comparison(a,b,tol):
    need(len(a)==len(b)==N,'incomplete phase coverage')
    worst=0.
    for x,y in zip(a,b):
        for k,atol in tol.items():
            u,v=x[k],y[k];scale=atol+REL*max(abs(u),abs(v))
            err=abs(u-v)/scale
            need(math.isfinite(err),'invalid convergence norm');worst=max(worst,err)
    return worst

def physical(row,l,maxima,check_laws):
    def measure(k,v):
        need(math.isfinite(v),'nonfinite physics residual')
        maxima[k]=max(maxima[k],abs(v))
    volume=[]
    for i,terms in l['storage'].items():
        prefix=f'd{i}/'
        s=[row[k]*factor for k,factor in terms]
        need(min(s)>=0 and sum(s)>0,'negative or empty domain storage')
        volume.append(math.fsum(s))
        if i in l['nodes']:
            measure('external_m3',row[prefix+'external'])
            ns=l['nodes'][i];es=l['edges'][i]
            for name,m in ns.items():
                p=row[prefix+name+'/p'];v=row[prefix+name+'/v'];kind=m['type']
                if kind in ('Pressure','Junction'):
                    measure('massless_volume_m3',v)
                elif check_laws:
                    E=1./m['C'] if kind=='C' else m['Ep']+m['Ea']*activation(row['t1_s'],m['activation'])
                    measure('node_pressure_pa',p-PA*E*(v*1e6-m['V0']))
            if check_laws:
                for name,m in es.items():
                    dp=row[prefix+m['from']+'/p']-row[prefix+m['to']+'/p']
                    expected=dp/PA*1e-6/m['R'];q=row[prefix+name+'/q']
                    if m['type']=='Valve':
                        expected=max(0.,expected);need(q>=-1e-16,'negative ideal-valve flow')
                    measure('branch_flow_m3_s',q-expected)
                for k,name in enumerate(l['dom'][i]['ports']):
                    q=l['ports'][i][k];measure('port_pressure_pa',row[prefix+name+'/p']-row[l['incidence'][q]])
        else:
            need(min(s)>0,'nonpositive native FV area')
            measure('native_volume_m3',volume[-1]-row[prefix+'native_volume'])
    return volume

def clock_equal(a,b):
    return abs(a-b)<=16*max(math.ulp(a),math.ulp(b),math.ulp(T))

def audit_history(history,receipts,l,origin,budget,nominal):
    data=rows(history,{'beat','phase','t0_s','t1_s'}|set(l['tol']))
    reports=rows(receipts,('beat','stable_cycles','worst_scaled_error','accepted_steps','rejected_steps','converged'))
    initial=data[0];need(initial['beat']==initial['phase']==0 and initial['t0_s']==initial['t1_s']==origin,'initial clock')
    need(all(initial[q]==0. for qs in l['ports'].values() for q in qs),'initial flow placeholders')
    n=len(reports);need(3<=n<=budget and len(data)==1+n*N,'incomplete/budget-exhausted beats')
    maxima=dict.fromkeys(LIMITS,0.);first=physical(initial,l,maxima,False);previous=first
    stable=0;prev_steps=prev_retries=0;comparisons=[];beats=[]
    min_windows=N*math.ceil((T/N)/nominal)
    for k,r in enumerate(reports,1):
        beat=data[1+(k-1)*N:1+k*N]
        need(r['beat']==k and all(r[x]>=0 and r[x].is_integer() for x in ('stable_cycles','accepted_steps','rejected_steps','converged')) and r['converged'] in (0.,1.),'invalid completed-beat counter')
        need(r['accepted_steps']-prev_steps>=min_windows and r['rejected_steps']>=prev_retries,'missing accepted-window count')
        for j,row in enumerate(beat,1):
            start=origin+T*(k-1+(j-1)/N);end=origin+T*(k-1+j/N)
            need(row['beat']==k and row['phase']==j and clock_equal(row['t0_s'],start) and clock_equal(row['t1_s'],end)
                 and row['t1_s']>row['t0_s'],'phase time grid')
            after=physical(row,l,maxima,True);dt=row['t1_s']-row['t0_s']
            for i,qs in l['ports'].items():
                e=after[i]-previous[i]-dt*math.fsum(row[q] for q in qs)
                maxima['domain_bin_m3']=max(maxima['domain_bin_m3'],abs(e))
            for qs in l['groups'].values():
                maxima['junction_bin_mean_m3_s']=max(maxima['junction_bin_mean_m3_s'],abs(math.fsum(row[q] for q in qs)))
            maxima['global_m3']=max(maxima['global_m3'],abs(math.fsum(after)-math.fsum(first)))
            previous=after
        if k==1:
            need(r['worst_scaled_error']==-1. and r['stable_cycles']==0.,'first-beat convergence declaration')
        else:
            worst=comparison(beat,beats[-1],l['tol'])
            stable=stable+1 if worst<=1. else 0
            need(math.isclose(r['worst_scaled_error'],worst,rel_tol=1e-10,abs_tol=1e-12),'periodic error mismatch')
            comparisons.append(worst)
        need(r['stable_cycles']==stable and bool(r['converged'])==(stable>=2),'wrong convergence streak')
        need(stable<2 or k==n,'integration beyond first convergence')
        prev_steps=r['accepted_steps'];prev_retries=r['rejected_steps'];beats.append(beat)
    need(stable>=2 and reports[-1]['converged']==1.,'periodic convergence not demonstrated')
    need(all(maxima[k]<=v for k,v in LIMITS.items()),'sampled physics/conservation limits: '+str(maxima))
    last=beats[-1];before=beats[-2][-1]
    transport={name:sgn*math.fsum((r['t1_s']-r['t0_s'])*r[q] for r in last)
               for name,(q,sgn) in l['sites'].items()}
    excursion={}
    for name in ('LV','RV'):
        key=l['chambers'][name];values=[before[key]]+[r[key] for r in last];excursion[name]=max(values)-min(values)
    ref=transport['systemic_out'];limit=2e-7+.005*abs(ref)
    checks={**{k:v for k,v in transport.items() if k.startswith('pulmonary_')},
            'regional_in':transport['region1_in']+transport['region2_in'],
            'regional_return':transport['region1_return']+transport['region2_return'],**excursion}
    err={k:abs(v-ref) for k,v in checks.items()}
    need(min(transport.values())>0 and min(excursion.values())>0 and max(err.values())<=limit,'closed-loop beat transport')
    return dict(cycles=n,stable_cycles=stable,comparisons=comparisons,accepted_steps=int(prev_steps),
                rejected_steps=int(prev_retries),maxima=maxima,transport_m3=transport,
                ventricular_excursion_m3=excursion,transport_errors_m3=err,transport_limit_m3=limit),initial,last[-1]

def checkpoint(raw,clock,l):
    need(bool(raw),'missing checkpoint')
    h=raw.splitlines()[0].decode('utf-8').split()
    need(len(h)==5 and h[:2]==['EONFULLFIELD','1'] and float(h[2])==clock
         and h[3:]==[str(len(l['groups'])),str(len(l['dom']))],'checkpoint header identity')

def audit(manifest,raw):
    need(set(raw)==set(RAW_NAMES),'incomplete raw evidence')
    l=layout(strict_json(manifest))
    pre,a,b=audit_history(raw[RAW_NAMES[0]],raw[RAW_NAMES[1]],l,0.,100,.0008)
    origin=b['t1_s']
    full,c,d=audit_history(raw[RAW_NAMES[2]],raw[RAW_NAMES[3]],l,origin,20,.00015)
    need(all(b[k]==c[k] for k in l['states']|set(l['groups'])),'full-field start not linked to prepared endpoint')
    checkpoint(raw['full-start.chk'],origin,l);checkpoint(raw['full-converged.chk'],d['t1_s'],l)
    need(raw['full-start.chk']!=raw['full-converged.chk'],'checkpoint did not advance')
    return dict(schema=1,status='pass',scope='29-cell seven-vessel sampled full-field periodic orbit; no full/reduced whole-beat equivalence, independent native substep, restart or energy qualification',
                preparation=pre,full_field=full,phase_bins=N,period_s=T,limits=LIMITS,
                manifest_sha256=sha(manifest),input_sha256={k:sha(v) for k,v in raw.items()})

def self_test():
    a=[{'x':1.} for _ in range(N)];b=[dict(x) for x in a]
    need(comparison(a,b,{'x':1.})==0.,'identical phases')
    b[17]['x']=3.
    need(comparison(a,b,{'x':1.})>1.,'interior phase drift')
    for fn in (lambda:comparison(a,b[:-1],{'x':1.}),lambda:strict_json(b'{"x":1,"x":2}'),
               lambda:rows(b'x,x\n1,2\n',('x',)),lambda:rows(b'x\nnan\n',('x',))):
        try:fn()
        except ValueError:continue
        raise AssertionError('malformed evidence accepted')
    print('periodic comparison and four refusal controls passed')

def faults(manifest,raw):
    def change(name,column,value,index):
        rr=list(csv.reader(io.StringIO(raw[name].decode())))
        rr[index][rr[0].index(column)]=value
        out=io.StringIO();csv.writer(out).writerows(rr)
        return dict(raw,**{name:out.getvalue().encode()})
    name='full/history.csv';header=raw[name].splitlines()[0].decode().split(',')
    area=next(x for x in header if x.endswith('/a'))
    q=next(x for x in header if x.startswith('q/d'))
    trials=[change(name,area,'-1',2),change(name,q,'1',2),change(name,'t1_s','0',2),
            change('full/beats.csv','stable_cycles','99',1),
            dict(raw,**{name:b'\n'.join(raw[name].splitlines()[:-1])+b'\n'}),
            dict(raw,**{'full-converged.chk':raw['full-start.chk']})]
    for bad in trials:
        try:audit(manifest,bad)
        except (ValueError,KeyError,IndexError,TypeError):continue
        raise AssertionError('damaged periodic evidence passed')
    return len(trials)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('manifest',type=pathlib.Path,nargs='?');p.add_argument('root',type=pathlib.Path,nargs='?')
    p.add_argument('receipt',type=pathlib.Path,nargs='?');a=p.parse_args()
    if a.self_test:self_test()
    else:
        need(all(x is not None for x in (a.manifest,a.root,a.receipt)),'manifest, root and receipt required')
        need(not a.receipt.exists() and not a.receipt.is_symlink(),'new receipt required')
        manifest=a.manifest.read_bytes();raw={k:(a.root/k).read_bytes() for k in RAW_NAMES}
        r=audit(manifest,raw);r['fault_injections_rejected']=faults(manifest,raw)
        with a.receipt.open('x',encoding='utf-8') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
        print(json.dumps(r,indent=2,sort_keys=True,allow_nan=False))
