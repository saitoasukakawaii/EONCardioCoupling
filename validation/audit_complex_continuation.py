#!/usr/bin/env python3
"""VAL-10c3b/c4a: independent retained-seed, whole-beat and restart audit.

Reuse the independent VAL-10c3a manifest/physical-law definitions, not a
production solver. Verify all accepted macro windows and both full/reduced
phase histories. Replay equality is sampled raw evidence plus byte-exact
checkpoint equality; the native driver additionally checks each replay step.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import zipfile
from itertools import groupby
import audit_complex_periodic as base

RUN=49450674242
HEAD='b5368531d3f5cb5c5e1304f4eae9d7e8bdaa5e02'
MID=20
MAX_DT=.00015
WINDOW_LIMITS={'domain_m3':2e-15,'junction_m3':1e-15,'native_work_j':2e-12,
               'inventory_m3':1e-9,'phase_exchange_m3':2e-15,'phase_volume_m3':2e-15}
STEP_HEADER='phase,window,t0_s,t1_s,cfl_full_s,cfl_reduced_s,full_newton,reduced_newton,full_internal,replayed'.split(',')
PORT_HEADER='phase,window,junction,domain,port,p_full_pa,p_reduced_pa,v_full_m3,v_reduced_m3,work_full_j,work_reduced_j'.split(',')
DOMAIN_HEADER='phase,window,domain,substeps_full,substeps_reduced,substeps_replay,volume_full_before_m3,volume_full_after_m3,volume_reduced_before_m3,volume_reduced_after_m3,external_full_m3,external_reduced_m3'.split(',')
RAW_NAMES=('full.csv','reduced.csv','replay.csv','windows.csv','ports.csv','domains.csv',
           'seed-roundtrip.chk','mid.chk','mid-restored.chk','full-final.chk','replay-final.chk','accepted_states.csv')
SEED_NAMES=('manifest.json','qualification.json','coupling-sha.txt','cardio0d-sha.txt','cardio1d-sha.txt',
            'overlay-sha256.txt')+tuple('raw/'+x for x in base.RAW_NAMES)

def need(ok,msg):
    if not ok:raise ValueError(msg)

def sha(b):return hashlib.sha256(b).hexdigest()

def accepted_source():
    path=pathlib.Path(__file__).parent/'receipts'/'val10c3a-periodic.json'
    source=base.strict_json(path.read_bytes())
    need(source['run_id']==RUN and source['head_sha']==HEAD and
         set(source['member_sha256'])==set(SEED_NAMES),'wrong periodic source registration')
    return source

def extract_seed(zip_path,metadata,destination):
    """Authenticate exact original workflow artifact, extract only bound files."""
    m=base.strict_json(metadata.read_bytes())
    need(m['name']=='native-complex-full-field-periodic-evidence' and m['expired'] is False
         and m['workflow_run']['id']==RUN and m['workflow_run']['head_sha']==HEAD,
         'wrong or expired source artifact identity')
    digest=m['digest'];need(isinstance(digest,str) and digest.startswith('sha256:'),
                            'missing provider artifact digest')
    with zip_path.open('rb') as f: actual=hashlib.file_digest(f,'sha256').hexdigest()
    source=accepted_source()
    need(m['id']==source['artifact_id'] and actual==source['archive_sha256'] and
         digest=='sha256:'+actual,'source artifact identity or digest mismatch')
    need(not destination.exists() and not destination.is_symlink(),'new seed directory required')
    with zipfile.ZipFile(zip_path) as z:
        entries=z.infolist()
        need(len(entries)==len({x.filename for x in entries}) and sum(x.file_size for x in entries)<=256*1024**2,
             'oversized or duplicate source ZIP')
        for x in entries:
            p=pathlib.PurePosixPath(x.filename)
            need(not p.is_absolute() and '..' not in p.parts and '\\' not in x.filename and not x.flag_bits&1,
                 'unsafe source ZIP')
        roots=[p for p in ('','evidence/') if p+'qualification.json' in z.namelist()]
        need(len(roots)==1,'ambiguous source evidence root')
        raw={n:z.read(roots[0]+n) for n in SEED_NAMES}
    validate_seed(raw)
    destination.mkdir()
    for n,b in raw.items():
        p=destination/n;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(b)
    (destination/'archive-identity.json').write_text(json.dumps(
        {'run_id':RUN,'head_sha':HEAD,'artifact_id':m['id'],'archive_sha256':actual},
        sort_keys=True,indent=2)+'\n')
    print('qualified original source bytes and every bound member verified')

def validate_seed(seed):
    source=accepted_source()
    need({k:sha(seed[k]) for k in SEED_NAMES}==source['member_sha256'],
         'accepted periodic member changed')
    q=base.strict_json(seed['qualification.json'])
    need(q==source['periodic_qualification'],'registered periodic receipt mismatch')
    need(q['schema']==1 and q['status']=='pass' and q['phase_bins']==base.N and q['period_s']==base.T
         and q['full_field']['stable_cycles']>=2 and q['fault_injections_rejected']==6,
         'source periodic orbit not independently qualified')
    need(q['manifest_sha256']==sha(seed['manifest.json'])
         and q['input_sha256']=={n:sha(seed['raw/'+n]) for n in base.RAW_NAMES},'source receipt/raw hash mismatch')
    need(seed['cardio0d-sha.txt'].decode().strip()=='01d285332ca03dda19558f3aeb7b230e3ce13f57'
         and seed['cardio1d-sha.txt'].decode().strip()=='2515d1f1d9487499c12ac8f14ae8bebbd9868ba6',
         'source upstream pins changed')
    actual=base.audit(seed['manifest.json'],{n:seed['raw/'+n] for n in base.RAW_NAMES})
    # Numerical receipts may have harmless last-digit platform differences;
    # require the same hashes, scope, cycle and step counts and fresh pass.
    for section in ('preparation','full_field'):
        for key in ('cycles','stable_cycles','accepted_steps','rejected_steps'):
            need(actual[section][key]==q[section][key],'source convergence receipt mismatch')
    need(actual['status']=='pass','source independent re-audit failed')
    return base.layout(base.strict_json(seed['manifest.json'])),q

def number(s):
    x=float(s);need(math.isfinite(x),'nonfinite ledger value');return x

def integer(s):
    x=int(s);need(str(x)==s and x>=0,'invalid ledger index');return x

def records(raw,header):
    r=csv.DictReader(io.StringIO(raw.decode('utf-8'),newline=''),strict=True)
    need(r.fieldnames==header,'unexpected raw ledger header')
    for x in r:
        need(None not in x and None not in x.values(),'malformed raw ledger')
        yield x

def phase_rows(raw,l):
    return base.rows(raw,{'beat','phase','t0_s','t1_s'}|set(l['tol']))

def verify_initial(row,reference,l,clock):
    need(row['beat']==1 and row['phase']==0 and row['t0_s']==row['t1_s']==clock,'initial sample clock')
    need(all(row[k]==reference[k] for k in l['states']|set(l['groups'])),'initial sample not linked to predecessor')
    need(all(row[k]==0 for qs in l['ports'].values() for k in qs),'initial flow placeholders')

def inspect_phases(rows,l,origin,reference):
    need(len(rows)==base.N+1,'missing whole beat')
    verify_initial(rows[0],reference,l,origin)
    maxima=dict.fromkeys(base.LIMITS,0.);initial=base.physical(rows[0],l,maxima,False);vols=[initial]
    for k,row in enumerate(rows[1:],1):
        a=origin+base.T*((k-1)/base.N);b=origin+base.T*(k/base.N)
        need(row['beat']==1 and row['phase']==k and base.clock_equal(row['t0_s'],a)
             and base.clock_equal(row['t1_s'],b) and row['t1_s']>row['t0_s'],'wrong paired phase clock')
        volume=base.physical(row,l,maxima,True);dt=row['t1_s']-row['t0_s']
        for i,qs in l['ports'].items():
            maxima['domain_bin_m3']=max(maxima['domain_bin_m3'],abs(volume[i]-vols[-1][i]-dt*math.fsum(row[q] for q in qs)))
        for qs in l['groups'].values():
            maxima['junction_bin_mean_m3_s']=max(maxima['junction_bin_mean_m3_s'],abs(math.fsum(row[q] for q in qs)))
        maxima['global_m3']=max(maxima['global_m3'],abs(math.fsum(volume)-math.fsum(initial)))
        vols.append(volume)
    need(all(maxima[k]<=v for k,v in base.LIMITS.items()),'sampled physical/conservation limits')
    transport={name:sgn*math.fsum((r['t1_s']-r['t0_s'])*r[q] for r in rows[1:])
               for name,(q,sgn) in l['sites'].items()}
    excursion={}
    for name in ('LV','RV'):
        vals=[r[l['chambers'][name]] for r in rows];excursion[name]=max(vals)-min(vals)
    ref=transport['systemic_out'];limit=2e-7+.005*abs(ref)
    checks={**{k:v for k,v in transport.items() if k.startswith('pulmonary_')},
            'regional_in':transport['region1_in']+transport['region2_in'],
            'regional_return':transport['region1_return']+transport['region2_return'],**excursion}
    need(min(transport.values())>0 and min(excursion.values())>0 and
         max(abs(v-ref) for v in checks.values())<=limit,'closed-loop transport mismatch')
    return vols,dict(maxima=maxima,transport_m3=transport,ventricular_excursion_m3=excursion,transport_limit_m3=limit)

def ledger(raw,l,origin,full,reduced,fvol,rvol):
    steps=records(raw['windows.csv'],STEP_HEADER)
    key=lambda x:(integer(x['phase']),integer(x['window']))
    portgroups=iter(groupby(records(raw['ports.csv'],PORT_HEADER),key))
    domaingroups=iter(groupby(records(raw['domains.csv'],DOMAIN_HEADER),key))
    previous=[fvol[0],rvol[0]]
    reference=[math.fsum(v) for v in previous]
    maxima=dict.fromkeys(WINDOW_LIMITS,0.)
    def measure(k,x):
        need(math.isfinite(x),'nonfinite residual');maxima[k]=max(maxima[k],abs(x))
    count=0;replayed=0;min_margin=math.inf;newton=0
    for p in range(1,base.N+1):
        start=origin+base.T*((p-1)/base.N);end=origin+base.T*(p/base.N)
        t=start;n=0
        sums=[{q:0. for qs in l['ports'].values() for q in qs} for _ in (0,1)]
        while t<end:
            row=next(steps,None);need(row is not None,'missing accepted window');n+=1;count+=1
            need(n<=20000 and key(row)==(p,n),'window order')
            a,b,cf,cr=(number(row[k]) for k in ('t0_s','t1_s','cfl_full_s','cfl_reduced_s'))
            cap=min(MAX_DT,.4*min(cf,cr));remaining=end-t
            expected=remaining if remaining<=cap else (.5*remaining if remaining<=2*cap else cap)
            need(a==t and b>a and b<=end and min(cf,cr)>0 and
                 base.clock_equal(b,t+expected) and b-a<=cap+16*math.ulp(b),'matched native CFL/time grid')
            need(0<=number(row['full_internal'])<=1e-11,'full nonlinear residual')
            newton+=integer(row['full_newton']);integer(row['reduced_newton'])
            rep=int(p>MID);need(integer(row['replayed'])==rep,'wrong replay coverage');replayed+=rep
            min_margin=min(min_margin,min(cf,cr)/(b-a))
            pg=next(portgroups,None);dg=next(domaingroups,None)
            need(pg is not None and dg is not None and pg[0]==dg[0]==(p,n),'missing accepted-window ledgers')
            exchange=[{},{}];pressures=[{},{}]
            for x in pg[1]:
                i,j=integer(x['domain']),integer(x['port'])
                need(i in l['ports'] and j<len(l['ports'][i]),'unknown port')
                q=l['ports'][i][j];joint=l['incidence'][q]
                need(q not in exchange[0] and x['junction']==joint[2:],'duplicate or relabelled port')
                for side,suffix in enumerate(('full','reduced')):
                    pp=number(x['p_'+suffix+'_pa']);vv=number(x['v_'+suffix+'_m3'])
                    exchange[side][q]=vv;pressures[side][q]=pp;sums[side][q]+=vv
                    work=x['work_'+suffix+'_j']
                    if i in l['vessels']:measure('native_work_j',number(work)-pp*vv)
                    else:need(work=='','fabricated native 0D work')
            need(set(exchange[0])==set(sums[0]) and set(exchange[1])==set(sums[1]),'incomplete port ledger')
            for qs in l['groups'].values():
                for side in (0,1):
                    need(all(pressures[side][q]==pressures[side][qs[0]] for q in qs),'inconsistent junction pressure')
                    measure('junction_m3',math.fsum(exchange[side][q] for q in qs))
            after=[{},{}];seen=set()
            for x in dg[1]:
                i=integer(x['domain']);need(i in l['ports'] and i not in seen,'duplicate or unknown domain');seen.add(i)
                need(integer(x['substeps_full'])==integer(x['substeps_reduced'])==1 and
                     integer(x['substeps_replay'])==rep,'hidden native subcycling/replay omission')
                for side,suffix in enumerate(('full','reduced')):
                    before=number(x['volume_'+suffix+'_before_m3']);v=number(x['volume_'+suffix+'_after_m3'])
                    ext=number(x['external_'+suffix+'_m3'])
                    need(before>0 and v>0 and ext==0.,'nonpositive inventory or external supply')
                    measure('phase_volume_m3',before-previous[side][i])
                    measure('domain_m3',v-before-math.fsum(exchange[side][q] for q in l['ports'][i])-ext)
                    after[side][i]=v
            need(seen==set(l['ports']),'incomplete domain ledger')
            previous=[[a[i] for i in range(len(l['dom']))] for a in after]
            for side in (0,1):measure('inventory_m3',math.fsum(previous[side])-reference[side])
            t=b
        need(t==end and n>0,'incomplete phase')
        for side,(history,volume) in enumerate(((full,fvol),(reduced,rvol))):
            for q,v in sums[side].items():measure('phase_exchange_m3',v-(end-start)*history[p][q])
            for i,v in enumerate(previous[side]):measure('phase_volume_m3',v-volume[p][i])
            # Phase pressures are the final accepted step values.
            for q,j in l['incidence'].items():need(history[p][j]==pressures[side][q],'phase pressure not linked to accepted ledger')
    need(next(steps,None) is None and next(portgroups,None) is None and next(domaingroups,None) is None,'extra ledger rows')
    need(newton>0 and replayed>0 and count>replayed,'empty nonlinear/restart coverage')
    need(all(maxima[k]<=v for k,v in WINDOW_LIMITS.items()),'accepted-window conservation/work gate: '+str(maxima))
    return dict(accepted_windows=count,replayed_windows=replayed,min_cfl_margin=min_margin,newton_iterations=newton,maxima=maxima)

def audit(seed,raw):
    need(set(raw)==set(RAW_NAMES),'incomplete continuation archive')
    l,q=validate_seed(seed)
    previous=phase_rows(seed['raw/full/history.csv'],l)
    last=previous[-1];origin=last['t1_s']
    full=phase_rows(raw['full.csv'],l);reduced=phase_rows(raw['reduced.csv'],l);replay=phase_rows(raw['replay.csv'],l)
    fvol,fphys=inspect_phases(full,l,origin,last);rvol,rphys=inspect_phases(reduced,l,origin,last)
    need(full[0]==reduced[0],'different common seed')
    mid=origin+base.T*(MID/base.N);end=origin+base.T
    need(len(replay)==base.N-MID+1,'incomplete second-half replay')
    verify_initial(replay[0],full[MID],l,mid)
    need(replay[1:]==full[MID+1:],'restored phase history not exact')
    need(raw['seed-roundtrip.chk']==seed['raw/full-converged.chk'] and raw['mid.chk']==raw['mid-restored.chk']
         and raw['full-final.chk']==raw['replay-final.chk'],'nonexact checkpoint bytes')
    for n,t in (('seed-roundtrip.chk',origin),('mid.chk',mid),('full-final.chk',end)):
        base.checkpoint(raw[n],t,l)
    need(len({raw['seed-roundtrip.chk'],raw['mid.chk'],raw['full-final.chk']})==3,'checkpoint did not advance')
    matched=base.comparison(full[1:],reduced[1:],l['tol'])
    periodic=base.comparison(full[1:],previous[-base.N:],l['tol'])
    need(matched<=1. and periodic<=1.,'whole-beat paired/periodic scaled difference')
    counts=ledger(raw,l,origin,full,reduced,fvol,rvol)
    return dict(schema=1,status='pass',scope='matched-grid 29-cell whole beat and exact sampled mid-beat restart; held-pressure native work only, not complete discrete energy or clinical qualification',
                source_run_id=RUN,source_head_sha=HEAD,source_qualification_sha256=sha(seed['qualification.json']),
                source_checkpoint_sha256=sha(seed['raw/full-converged.chk']),manifest_sha256=sha(seed['manifest.json']),
                origin_s=origin,midpoint_s=mid,end_s=end,paired_worst_scaled_error=matched,
                continuation_worst_scaled_error=periodic,full_field=fphys,reduced=rphys,windows=counts,
                limits=WINDOW_LIMITS,input_sha256={k:sha(v) for k,v in raw.items()})

def self_test():
    need(integer('2')==2 and number('1.25')==1.25,'valid ledger primitives')
    for fn in (lambda:integer('02'),lambda:number('nan'),
               lambda:list(records(b'a,a\n1,2\n',['a'])),
               lambda:list(records(b'a,b\n1\n',['a','b']))):
        try:fn()
        except ValueError:continue
        raise AssertionError('invalid ledger accepted')
    a=[{'x':0.} for _ in range(base.N)];b=[dict(x) for x in a];b[17]['x']=2.
    need(base.comparison(a,b,{'x':1.})>1.,'interior mismatch not detected')
    print('matched-ledger refusal and phase comparison controls passed')

def faults(seed,raw):
    def change(name,column,value):
        r=list(csv.reader(io.StringIO(raw[name].decode())))
        r[1][r[0].index(column)]=value
        out=io.StringIO();csv.writer(out).writerows(r)
        return dict(raw,**{name:out.getvalue().encode()})
    trials=[change('domains.csv','substeps_full','2'),change('ports.csv','v_full_m3','1'),
            change('windows.csv','t0_s','0'),dict(raw,**{'mid-restored.chk':raw['seed-roundtrip.chk']}),
            dict(raw,**{'replay-final.chk':raw['mid.chk']}),
            dict(raw,**{'replay.csv':b'\n'.join(raw['replay.csv'].splitlines()[:-1])+b'\n'})]
    for bad in trials:
        try:audit(seed,bad)
        except (ValueError,KeyError,IndexError,TypeError):continue
        raise AssertionError('corrupted continuation evidence passed')
    return len(trials)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true');p.add_argument('--extract-seed',type=pathlib.Path)
    p.add_argument('--metadata',type=pathlib.Path);p.add_argument('--seed',type=pathlib.Path)
    p.add_argument('--raw',type=pathlib.Path);p.add_argument('--receipt',type=pathlib.Path);a=p.parse_args()
    if a.self_test:self_test()
    elif a.extract_seed is not None:
        need(a.metadata is not None and a.seed is not None,'metadata and seed destination required')
        extract_seed(a.extract_seed,a.metadata,a.seed)
    else:
        need(all(x is not None for x in (a.seed,a.raw,a.receipt)),'seed, raw and new receipt required')
        need(not a.receipt.exists() and not a.receipt.is_symlink(),'new receipt required')
        seed={n:(a.seed/n).read_bytes() for n in SEED_NAMES};raw={n:(a.raw/n).read_bytes() for n in RAW_NAMES}
        r=audit(seed,raw);r['fault_injections_rejected']=faults(seed,raw)
        with a.receipt.open('x',encoding='utf-8') as f:json.dump(r,f,sort_keys=True,indent=2,allow_nan=False);f.write('\n')
        print(json.dumps(r,sort_keys=True,indent=2,allow_nan=False))

