#!/usr/bin/env python3
"""Independent, offline VAL-10b audit of the actual archived complex loop."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys
import zipfile

ARTIFACT = 16748235110
RUN = 49273847436
SHA = 'eb9b9939ea851a7329a3923600100c2ae5bc3bc740d28a398ebbeb469f90414b'
HEAD = '21bd7debf1ea2c6a3392d3bab4652c3b9d7e8bd3'
LIMITS = {'phase_domain_m3':1e-11,'global_m3':1e-9,'interface_flow_m3_s':1e-10,
          'transport_abs_m3':2e-7,'transport_rel':.005,'passive_pressure_pa':1e-5}


def need(ok, message):
    if not ok:
        raise ValueError(message)


def digest(b):
    return hashlib.sha256(b).hexdigest()


def unique(pairs):
    d = {}
    for k,v in pairs:
        need(k not in d,'duplicate JSON key'); d[k]=v
    return d


def audit(manifest, meta, done, channels, labels, previous, last, history):
    s=manifest['settings']; dom=manifest['domains']; p=s['periodic']; T=60/s['hr']; N=p['phases']
    need(done=={'status':'completed','mode':'periodic','converged':True} and meta['converged'] is True,
         'run not completed and converged')
    need(meta['period_s']==T and meta['phases']==N and meta['relative']==p['relative'], 'registered phase controls changed')
    need(len(dom)==10 and len(manifest['junctions'])==10, 'wrong registered topology')
    names=[r['channel'] for r in channels]; info={r['channel']:r for r in channels}; lab={r['channel']:r for r in labels}
    need(len(names)==len(set(names))==len(labels)==len(lab) and set(names)==set(lab),'ambiguous channel map')
    def num(x):
        y=float(x);need(math.isfinite(y),'nonfinite evidence');return y
    def row_values(rows):
        need(len(rows)==N,'missing phase rows'); out=[]
        for j,r in enumerate(rows,1):
            need(set(r)==set(names)|{'phase_s'} and abs(num(r['phase_s'])-T*j/N)<=1e-13,'wrong phase grid')
            out.append({k:num(r[k]) for k in names})
        return out
    prev=row_values(previous); cur=row_values(last)
    abs_tol={k:num(info[k]['abs_tol']) for k in names};need(min(abs_tol.values())>0,'invalid tolerance')
    worst=max((abs(b[k]-a[k])/(abs_tol[k]+p['relative']*max(abs(a[k]),abs(b[k]))),j,k)
              for j,(a,b) in enumerate(zip(prev,cur),1) for k in names)
    need(worst[0]<=1 and math.isclose(worst[0],meta['worst_scaled_error'],rel_tol=1e-10,abs_tol=1e-12),'periodic residual disagreement')
    need(worst[1]==meta['worst_phase']+1 and worst[2]==names[meta['worst_channel']],'worst channel disagreement')
    def select(i,obj,kind):
        found=[k for k,l in lab.items() if l['domain']==str(i) and l['object']==obj and l['cell']=='' and info[k]['kind']==kind]
        need(len(found)==1,'missing unique lumped channel '+obj);return found[0]
    stores={}; nodes={}; vessels={}; ports={}; passive=[]
    for i,d in enumerate(dom):
        stores[i]=[];ports[i]=[f'q_d{i}_p{j}' for j in range(len(d['ports']))]
        need(all(info[k]['kind']=='interface_inward_flow_m3_s' for k in ports[i]),'missing port channel')
        if d['dimension']=='0d':
            for m in d['config']['modules']:
                typ=m['type']; name=m['name']
                if typ=='Pressure':need(name in d['ports'],'external pressure supply')
                if typ not in ('C','Chamber'):continue
                v=select(i,name,'volume_m3');q=select(i,name,'pressure_pa')
                need(name not in nodes,'duplicate storage');nodes[name]=(i,v,q)
                stores[i].append((v,1.))
                if typ=='C':passive.append((v,q,m['C'],m['V0']))
        elif d['dimension']=='1d':
            for v in d['config']['network']:
                name=v['label'];need(name not in vessels,'duplicate vessel');vessels[name]=(i,v)
                dx=v['L']/v['M']
                for j in range(v['M']):
                    k=f'd{i}_{name}_a_{j}'; q=f'd{i}_{name}_q_{j}'
                    for ch,kind in ((k,'area_m2'),(q,'flow_m3_s')):
                        l=lab[ch];need(info[ch]['kind']==kind and l['domain']==str(i) and l['object']==name and l['cell']==str(j)
                                      and math.isclose(num(l['x_m']),(j+.5)*dx,rel_tol=1e-12,abs_tol=dx*1e-12),'wrong native mesh')
                    stores[i].append((k,dx))
        else:raise ValueError('unsupported domain')
        need(stores[i],'missing domain inventory')
    need(set(vessels)=={'aorta','artery1','artery2','vein1','vein2','pulmArtery','pulmVein'},'wrong vessel set')
    need(set(nodes)=={'AO','PA','LA','LV','RA','RV','BED1','BED2','SV1','SV2','LUNG'},'wrong storage set')
    junctions=[];used=[]
    for j in manifest['junctions']:
        keys=[ports[e['model']][e['port']] for e in j['ports']]
        need(len(keys)>=2 and all(info[k]['junction']==j['name'] for k in keys),'junction incidence mismatch')
        junctions.append(keys);used.extend(keys)
    need(sorted(used)==sorted(k for v in ports.values() for k in v),'port not coupled exactly once')
    def volumes(row):
        result=[]
        for i in stores:
            vals=[row[k]*dx for k,dx in stores[i]];need(min(vals)>0,'nonpositive physical storage');result.append(math.fsum(vals))
        return result
    dt=T/N; first=volumes(prev[-1]); before=first; maxd=maxg=maxj=maxp=0.; integrated={k:0. for k in used}
    for r in prev+cur:
        volumes(r)
        for v,q,C,V0 in passive:
            maxp=max(maxp,abs(r[q]-133.322387415*(r[v]*1e6-V0)/C))
        for group in junctions:maxj=max(maxj,abs(math.fsum(r[k] for k in group)))
    for r in cur:
        after=volumes(r)
        for i,keys in ports.items():
            maxd=max(maxd,abs(after[i]-before[i]-dt*math.fsum(r[k] for k in keys)))
            for k in keys:integrated[k]+=dt*r[k]
        maxg=max(maxg,abs(math.fsum(after)-math.fsum(first)));before=after
    cycles=meta['cycles'];need(len(history)==cycles and 2<=cycles<=p['max_cycles'],'incomplete cycle history')
    stable=0; last_count=last_retry=0; maxhist=0.
    for b,r in enumerate(history,1):
        count=int(r['accepted_steps']);retry=int(r['rejected_steps']);need(int(r['cycle'])==b and count>last_count and retry>=last_retry,'history counters')
        need(num(r['external_inward_m3'])==0 and num(r['inventory_change_m3'])==num(r['global_budget_m3']),'external mass or history budget')
        maxhist=max(maxhist,abs(num(r['inventory_change_m3'])))
        if b==1:need(not r['worst_scaled_error'] and not r['worst_channel'],'first beat compared')
        else:stable=stable+1 if num(r['worst_scaled_error'])<=1 else 0
        need(stable==int(r['stable_cycles']) and (stable<p['consecutive'] or b==cycles),'invalid stopping rule')
        last_count,last_retry=count,retry
    need(stable==meta['stable_cycles']>=p['consecutive'] and last_count==meta['accepted_steps'] and last_retry==meta['rejected_steps'],'history final counters')
    need(math.isclose(num(history[-1]['worst_scaled_error']),worst[0],rel_tol=1e-10,abs_tol=1e-12),'last history error')
    def flow(v,end):
        i,x=vessels[v];k=ports[i][dom[i]['ports'].index(x[end])]
        return integrated[k]*(1 if end=='sn' else -1)
    groups={'systemic_out':flow('aorta','sn'),'region1_in':flow('artery1','tn'),'region2_in':flow('artery2','tn'),
            'region1_return':flow('vein1','tn'),'region2_return':flow('vein2','tn'),
            'pulmonary_out':flow('pulmArtery','sn'),'pulmonary_distal':flow('pulmArtery','tn'),
            'pulmonary_venous_in':flow('pulmVein','sn'),'pulmonary_return':flow('pulmVein','tn')}
    chamber={}
    for name in ('LV','RV'):
        _,v,q=nodes[name];vv=[prev[-1][v]]+[r[v] for r in cur];pp=[prev[-1][q]]+[r[q] for r in cur]
        chamber[name]={'min_volume_m3':min(vv),'max_volume_m3':max(vv),'volume_excursion_m3':max(vv)-min(vv),
            'sampled_pressure_range_pa':[min(pp),max(pp)],'sampled_ejection_fraction':(max(vv)-min(vv))/max(vv),
            'sampled_pressure_volume_work_j':-math.fsum((a+b)/2*(y-x) for a,b,x,y in zip(pp,pp[1:],vv,vv[1:]))}
    ref=groups['systemic_out'];need(min(groups.values())>0 and min(x['volume_excursion_m3'] for x in chamber.values())>0,'nonpositive transport')
    compares=[groups['region1_in']+groups['region2_in'],groups['region1_return']+groups['region2_return'],
              *(groups[k] for k in groups if k.startswith('pulmonary_')),*(x['volume_excursion_m3'] for x in chamber.values())]
    maxtransport=max(abs(v-ref) for v in compares);limit=LIMITS['transport_abs_m3']+LIMITS['transport_rel']*ref
    need(maxd<=LIMITS['phase_domain_m3'] and max(maxg,maxhist)<=LIMITS['global_m3'] and maxj<=LIMITS['interface_flow_m3_s']
         and maxp<=LIMITS['passive_pressure_pa'] and maxtransport<=limit,'independent physical gate failed')
    return {'cycles':cycles,'accepted_windows':last_count,'retries':last_retry,'channels':len(names),'worst_scaled_error':worst[0],
            'worst_channel':worst[2],'worst_phase_index':worst[1],'max_phase_domain_balance_m3':maxd,'max_phase_global_drift_m3':maxg,
            'max_history_drift_m3':maxhist,'max_junction_flow_residual_m3_s':maxj,'max_passive_pressure_residual_pa':maxp,
            'transport_m3_per_beat':groups,'max_transport_mismatch_m3':maxtransport,'transport_limit_m3':limit,
            'cardiac_output_l_min':ref/T*60000,'regional_inflow_fraction':[groups['region1_in']/(groups['region1_in']+groups['region2_in']),groups['region2_in']/(groups['region1_in']+groups['region2_in'])],
            'ventricles':chamber,'initial_final_beat_inventory_m3':math.fsum(first),'final_inventory_m3':math.fsum(before),
            'pv_work_scope':'phase-sampled trapezoidal -integral(P dV); no forced closure; diagnostic only, not discrete energy acceptance'}


def review(path):
    raw=path.read_bytes();need(digest(raw)==SHA,'archive digest mismatch');hashes={}
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        need(len(z.namelist())==len(set(z.namelist())) and sum(i.file_size for i in z.infolist())<256*1024**2,'ambiguous archive')
        def read(n):
            b=z.read(n);hashes[n]=digest(b);return b
        def js(n):return json.loads(read(n),object_pairs_hook=unique)
        def table(n):
            r=csv.DictReader(io.StringIO(read('native/'+n).decode()),strict=True);rows=list(r)
            need(r.fieldnames and len(r.fieldnames)==len(set(r.fieldnames)) and all(None not in a and None not in a.values() for a in rows),'invalid CSV');return rows
        need(read('solver.exit').strip()==b'0','solver failed')
        rev={k:read(k+'-sha.txt').decode().strip() for k in ('coupling','cardio0d','cardio1d')}
        need(rev['cardio0d']=='01d285332ca03dda19558f3aeb7b230e3ce13f57' and rev['cardio1d']=='df4f7c765270efc3cefe40e0a614ce08832d5869','wrong native pins')
        exe=read('executable-sha256.txt').decode().split()[0];read('systemic_pulmonary_multiterritory.eon')
        args=[js('manifest.json'),js('native/periodic.json'),js('native/complete.json'),*(table(n) for n in ('periodic_channels.csv','periodic_labels.csv','periodic_previous.csv','periodic_last.csv','periodic_history.csv'))]
        result=audit(*args)
    return {'schema':1,'status':'pass','scope':'actual synthetic systemic-pulmonary periodic archive; no solver execution, no clinical/literature validation',
            'run_id':RUN,'artifact_id':ARTIFACT,'pr_head_sha':HEAD,'archive_sha256':SHA,'executed_revisions':rev,'declared_executable_sha256':exe,
            'input_sha256':hashes,'limits':LIMITS,'results':result,'limitations':['no accepted internal substep trace in this archive','not independent time/space refinement','PV work sampled diagnostic only']}


if __name__=='__main__':
    source,output=map(pathlib.Path,sys.argv[1:]);need(not output.exists() and not output.is_symlink(),'new receipt required')
    result=review(source)
    with output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['results'],indent=2,sort_keys=True,allow_nan=False))
