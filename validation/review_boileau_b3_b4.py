#!/usr/bin/env python3
"""Independent archived B3/B4 native ledger review. No solver or production auditor.

Read the exact Actions ZIP bytes, reconstruct the original Fourier inlet and
FVM reference, verify the registered mesh/time grid and physical inputs, and
stream all accepted native windows. The paper's additional DCG/3D/radius
metrics and legacy internal substep instrumentation are outside this review.
"""
import argparse
import ast
import copy
import hashlib
import io
import itertools
import json
import math
import pathlib
import re
import zipfile
import numpy as np
import yaml

AUTHOR_SHA = '25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b'
DERIVED_SHA = '76c315faf227d456656ae6ceb22c1e0325cb008b56b9741bbfc94eb9e99c75bb'
FAILED_SHA = '3993ba85a4ae0415a32552732d4bf2dfe1cf7e22e51790bc8b07b635725e5f1c'
LEVELS = {'space_coarse':(4,32000),'space_medium':(2,32000),
          'fine':(1,32000),'time_coarse':(1,8000),'time_medium':(1,16000)}
PINS = {'cardio0d':'01d285332ca03dda19558f3aeb7b230e3ce13f57',
        'cardio1d':'bdcadfe75d8cf5201c5008143ec2ad5d664f0e71'}
CASES = {
    3: dict(run=49299538071, artifact=16760619368,
            archive_sha='615a4cac6d9e00a03d02d6c07c6f2a65d19e2062b881c0f1f49f96d02dcfa8ee',
            plan_sha='ece1876faea340560d5252e877ecf6ed15ff5b89930dde8f1b948035232719cc',
            audit_sha='8af4dd6888ebc76c1822d541230e10ddc9f7a220c1e6bd3ac4568478c6e077e6',
            coupling='782fa74e82a5ea5017e73433bf410400f62a01cc', T=.955, cycles=24,
            vessels=[('uta',1,2,.24137,.012,400000.,.0012,64)],
            loads={2:(1.1752e7,1.1167e8,1.0163e-8)},
            sites=[('mid','uta',.24137/2)],
            refs=[('mid','FVM.txt','28eaafb04b7dcb5e208e8981a1735fcd64ef27881f9fea95a00adbbfe97c3eea')],
            inlet_sha='6f1bceebc6875f2e42014fa09c7824088b2e64a9f2426cfbb07182050ba563e0', beat=19, cols=5),
    4: dict(run=49273332580, artifact=16755247791,
            archive_sha='bed1bc0639baeba258dd3e9a6ec078fcfb87e23710b5d128971d5ae4e23324e8',
            plan_sha='0fd2b9c10e74f09bb0d47cbc06d2880bf3fd6876b1a9738ccc5cf12ab8373c09',
            audit_sha='7a3b1a9527ac926e8b80e1d9fe6296cad55da75be85a68da4a3f6d4400a5db8c',
            coupling='57e40987920b4c5d1d72b3e8d2e228f7e59cd229', T=1.1, cycles=32,
            vessels=[('aorta',1,2,.086,.0086,500000.,.001032,24),
                     ('iliac_left',2,3,.085,.006,700000.,.00072,24),
                     ('iliac_right',2,4,.085,.006,700000.,.00072,24)],
            loads={3:(6.8123e7,3.1013e9,3.6664e-10),4:(6.8123e7,3.1013e9,3.6664e-10)},
            sites=[('aorta_mid','aorta',.086/2),('iliac_mid','iliac_left',.085/2),
                   ('iliac_other','iliac_right',.085/2)],
            refs=[('aorta_mid','FVM_AortaMid.txt','267cbb8f6c80ebd244a2112183c11877d26ac569f49dedf4d601bd674e200cfc'),
                  ('iliac_mid','FVM_IliacMid.txt','57a0042f3f783a98850748cec6d711311616b4824d0467ced3467c77663ec332')],
            inlet_sha='689f40f6eb9f0b1bd4d8cc443bfc90194bdf43a1f0008d71cb969284f2a3aac9', beat=26, cols=4)}
LIMITS = {'inlet_m3':2e-15,'native_mass_m3':2e-13,'junction_m3':2e-14,
          'rcr_pressure_pa':1e-3,'rcr_port_m3':2e-13,'rcr_distal_m3':2e-13,
          'rcr_storage_m3':2e-13,'global_mass_m3':1e-12}
BASE = 'cycle,window,t0_s,t1_s,cfl_dt_s,requested_in_m3,actual_in_m3,v1_before_m3,v1_after_m3'.split(',')
KINDS = ('pressure_pa','pc_before_pa','pc_after_pa','v0_delta_m3','external_m3','q0_m3','q1_m3')
SAMPLES = 1000
CHUNK = 16384

def need(ok, message):
    if not ok:
        raise ValueError(message)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def file_sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def js(raw):
    def unique(pairs):
        d = {}
        for k,v in pairs:
            need(k not in d,'duplicate JSON key')
            d[k]=v
        return d
    def reject(x):
        raise ValueError('nonfinite JSON: '+x)
    return json.loads(raw,object_pairs_hook=unique,parse_constant=reject)

def maximum(x):
    need(np.size(x)>0 and np.isfinite(x).all(),'missing or nonfinite values')
    return float(np.max(np.abs(x)))

def same(a,b,tol,message):
    a,b=np.asarray(a),np.asarray(b)
    need(a.shape==b.shape and maximum(a-b)<=tol,message)

def safe_members(z,cap):
    entries=z.infolist()
    need(len(entries)==len({x.filename for x in entries}) and sum(x.file_size for x in entries)<=cap,
         'duplicate or oversized ZIP')
    for x in entries:
        p=pathlib.PurePosixPath(x.filename)
        need(not p.is_absolute() and '..' not in p.parts and '\\' not in x.filename and not x.flag_bits&1,
             'unsafe archive member')

def array(raw,header=None,delimiter=','):
    if header is not None:
        need(raw.split(b'\n',1)[0].strip().decode('ascii')==','.join(header),'CSV header mismatch')
    a=np.loadtxt(io.BytesIO(raw),delimiter=delimiter,skiprows=int(header is not None),ndmin=2,comments=None)
    need(len(a)>0 and np.isfinite(a).all() and (header is None or a.shape[1]==len(header)), 'invalid table')
    return a

def fourier(raw,T):
    text=raw.decode('ascii')
    declared=re.search(r'period T=([0-9.]+)',text)
    need(declared and float(declared[1])==T,'author period mismatch')
    lines=[x.split('=',1)[1] for x in text.splitlines() if x.startswith('inflow=')]
    need(len(lines)==1,'missing original Fourier formula')
    tree=ast.parse(lines[0],mode='eval')
    t=np.linspace(0,T,10001)
    def visit(n):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):return float(n.value)
        if isinstance(n,ast.Name) and n.id in ('PI','T','t'):return {'PI':math.pi,'T':T,'t':t}[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
            return visit(n.operand)*(1 if isinstance(n.op,ast.UAdd) else -1)
        if isinstance(n,ast.BinOp):
            a,b=visit(n.left),visit(n.right)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=='sin' and len(n.args)==1 and not n.keywords:
            return np.sin(visit(n.args[0]))
        raise ValueError('unsupported Fourier expression')
    q=visit(tree.body)*1e-6
    need(q.shape==t.shape and np.isfinite(q).all() and abs(q[0]-q[-1])<=1e-12,'invalid periodic inlet')
    return np.column_stack((t,q))

def author_data(path,benchmark,c):
    need(file_sha(path)==AUTHOR_SHA,'wrong original author ZIP bytes')
    with zipfile.ZipFile(path) as outer:
        safe_members(outer,512*1024**2)
        raw=outer.read('derived.zip');need(sha(raw)==DERIVED_SHA,'wrong derived author archive')
        metadata={x:outer.read(x) for x in ('receipt.json','derived.provenance.json','metadata.json')}
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            safe_members(z,512*1024**2)
            roots={n.split('/')[0] for n in z.namelist() if n.startswith('Benchmark'+str(benchmark)+'_')}
            need(len(roots)==1,'ambiguous author benchmark')
            root=roots.pop()+'/'
            inlet_raw=z.read(root+'inflow.txt')
            need(sha(inlet_raw)==c['inlet_sha'],'wrong inlet member')
            inlet=fourier(inlet_raw,c['T'])
            curves=[]
            for site,name,digest in c['refs']:
                b=z.read(root+'NumData/'+name);need(sha(b)==digest,'wrong FVM member')
                a=array(b,delimiter=None);T=c['T'];lo=c['beat']*T;hi=(c['beat']+1)*T
                need(a.shape[1]==c['cols'] and np.all(np.diff(a[:,0])>0) and a[0,0]<=lo<hi<=a[-1,0],
                     'invalid author phase support')
                t=np.r_[lo,a[(a[:,0]>lo)&(a[:,0]<hi),0],hi]
                phase=t-lo;phase[0]=0.;phase[-1]=T
                curves.append((site,phase,np.interp(t,a[:,0],a[:,1])*1e3,np.interp(t,a[:,0],a[:,2])*1e-6))
            grid=np.unique(np.concatenate([x[1] for x in curves]));values=[grid];names=['phase_s']
            gates={}
            for site,phase,p,q in curves:
                for name,values0,frac,floor in ((site+'_P',p,.01,1e-8),(site+'_Q',q,.02,1e-15)):
                    names.append(name);values.append(np.interp(grid,phase,values0))
                    gates[name]=(frac*maximum(values0),floor)
            return inlet,np.column_stack(values),names,gates,metadata

def expected_inputs(c,sf,n):
    vessels=[]
    for name,sn,tn,L,r,E,h,m in c['vessels']:
        v=dict(label=name,sn=sn,tn=tn,L=L,Rp=r,Rd=r,E=E,Pd=9466.6666666667,Pinit=0.,
               Pext=0.,gamma_profile=9,reconstruction='mc',wellBalancedArtery=True,h0=h,M=m//sf)
        if sn==1:v['inlet']='external'
        if tn in c['loads']:v['outletType']='external'
        vessels.append(v)
    net={'blood':{'rho':1060.,'mu':.004,'sigma':.5},
         'solver':{'Period':c['T'],'Ccfl':.8,'couplingConservativeJunctions':True},'network':vessels}
    case=dict(network_yaml='network.yaml',inlet_file='inflow.dat',cycles=c['cycles'],
              samples_per_cycle=SAMPLES,cfl_fraction=.75,boundary='rcr',
              loads=[dict(node=k,Rp=v[0],Rd=v[1],C=v[2],Pout=0.,Pc_initial=0.) for k,v in c['loads'].items()],
              sites=[dict(name=s,vessel=v,location_m=x) for s,v,x in c['sites']],coupling_steps_per_cycle=n)
    return net,case

def waveform_layout(c,nodes):
    return ['cycle','phase_s','t_s','volume_1d','load_storage','cumulative_in','cumulative_distal']+[
        site+'_'+k for site,_,_ in c['sites'] for k in ('P','Q','A')]+['pc_'+str(k) for k in nodes]

def residuals(w,expected,loads):
    h=w[:,3]-w[:,2];actual=w[:,6]
    native=w[:,8]-w[:,7]-actual;combined=native.copy()
    distal=np.zeros(len(w));pcs=[];oldpcs=[]
    r={'inlet_m3':max(maximum(w[:,5]-expected),maximum(actual-expected))}
    for j,(Rp,Rd,C) in enumerate(loads):
        p,old,new,dv,ext,q0,q1=w[:,9+7*j:16+7*j].T
        pc=(C*old+h*p/Rp)/(C+h*(1/Rp+1/Rd))
        local={'rcr_pressure_pa':maximum(new-pc),'rcr_port_m3':maximum(q0-h*(p-new)/Rp),
               'rcr_distal_m3':maximum(ext+h*new/Rd),'rcr_storage_m3':max(maximum(dv-C*(new-old)),maximum(dv-q0-ext)),
               'junction_m3':maximum(q0+q1)}
        for key,v in local.items():r[key]=max(r.get(key,0.),v)
        native-=q1;combined+=dv-ext;distal-=ext;pcs.append(new);oldpcs.append(old)
    r['native_mass_m3']=maximum(native)
    return r,combined,distal,np.column_stack(pcs),np.column_stack(oldpcs)

def audit_windows(z,path,c,n,inlet,wave,wh):
    T=c['T'];cycles=c['cycles'];total=n*cycles
    phase=np.tile(T*(np.arange(SAMPLES+1)/SAMPLES),cycles)
    ci=np.repeat(np.arange(1,cycles+1),SAMPLES+1)
    need(wave.shape==(len(ci),len(wh)) and np.array_equal(wave[:,0],ci),'sample count or cycle identities')
    same(wave[:,1],phase,1e-12,'sample phase grid')
    same(wave[:,2],T*(ci-1)+phase,1e-11,'sample clock')
    idx=((ci-1)*n+np.tile(np.arange(SAMPLES+1)*(n//SAMPLES),cycles)).astype(int)
    need(wave[0,5]==wave[0,6]==0.,'nonzero initial cumulative transport')
    hsh=hashlib.sha256();off=0;pt=0.;pv=None;prevpc=None;cum_in=cum_out=cum_mass=0.;margin=math.inf
    maxima=dict.fromkeys(LIMITS,0.);nodes=None
    with z.open(path) as f:
        head=f.readline();hsh.update(head);header=head.rstrip(b'\r\n').decode('ascii').split(',')
        tail=header[len(BASE):];nodes=[int(x.rsplit('_',1)[1]) for x in tail[::len(KINDS)]]
        need(header[:len(BASE)]==BASE and len(nodes)==len(c['loads']) and set(nodes)==set(c['loads']) and
             tail==[f'{k}_{node}' for node in nodes for k in KINDS],'native window schema or load identity')
        need(wh==waveform_layout(c,nodes),'native wave/load ordering mismatch')
        pc_cols=[wh.index('pc_'+str(k)) for k in nodes];loads=[c['loads'][k] for k in nodes]
        for lines in iter(lambda:list(itertools.islice(f,CHUNK)),[]):
            hsh.update(b''.join(lines))
            w=np.loadtxt(lines,delimiter=',',ndmin=2,comments=None)
            need(w.shape==(len(lines),len(header)) and np.isfinite(w).all(),'malformed native window')
            count=len(w);ids=np.arange(off,off+count);cycle=ids//n+1;step=ids%n+1
            need(np.array_equal(w[:,0],cycle) and np.array_equal(w[:,1],step) and off+count<=total,'window count/order')
            t0,t1,cfl=w[:,2],w[:,3],w[:,4];h=t1-t0;target=T*((cycle-1)+step/n)
            need(t0[0]==pt and np.array_equal(t0[1:],t1[:-1]) and np.all(h>0) and
                 np.all(h<=.75*cfl) and np.all(np.abs(t1-target)<=16*np.spacing(target)),'fixed clock or CFL')
            need(np.all(w[:,7:9]>0) and np.array_equal(w[1:,7],w[:-1,8]),'native volume discontinuity')
            if pv is not None:need(w[0,7]==pv,'cross-chunk native volume discontinuity')
            expected=np.interp(np.fmod(t0+.5*h,T),inlet[:,0],inlet[:,1])*h
            r,combined,distal,pcs,olds=residuals(w,expected,loads)
            if prevpc is None:
                same(olds[0],np.zeros(len(nodes)),1e-10,'initial RCR pressure')
                same(wave[0,pc_cols],olds[0],1e-9,'initial sampled capacitor state')
                need(abs(wave[0,3]-w[0,7])<=1e-19,'initial sampled inventory')
            else:same(olds[0],prevpc,1e-10,'cross-chunk RCR history discontinuity')
            if count>1:same(olds[1:],pcs[:-1],1e-10,'RCR history discontinuity')
            x_in=cum_in+np.cumsum(w[:,6]);x_out=cum_out+np.cumsum(distal);x_mass=cum_mass+np.cumsum(combined)
            r['global_mass_m3']=maximum(x_mass)
            for k,v in r.items():maxima[k]=max(maxima[k],v)
            lo=np.searchsorted(idx,off,side='right');hi=np.searchsorted(idx,off+count,side='right')
            if hi>lo:
                pick=idx[lo:hi]-off-1
                same(wave[lo:hi,3],w[pick,8],1e-19,'sampled native inventory')
                same(wave[lo:hi][:,pc_cols],pcs[pick],1e-9,'sampled capacitor state')
                same(wave[lo:hi,5],x_in[pick],1e-14,'sampled cumulative inlet')
                same(wave[lo:hi,6],x_out[pick],1e-14,'sampled cumulative distal volume')
            off+=count;pt=t1[-1];pv=w[-1,8];prevpc=pcs[-1]
            cum_in,cum_out,cum_mass=x_in[-1],x_out[-1],x_mass[-1];margin=min(margin,float(np.min(cfl/h)))
    need(off==total and nodes is not None,'missing native windows')
    need(all(maxima[k]<=v for k,v in LIMITS.items()),'independent native conservation/RCR gate')
    storage=sum(c['loads'][k][2]*wave[:,wh.index('pc_'+str(k))] for k in nodes)
    same(wave[:,4],storage,1e-17,'sampled RCR storage')
    drift=maximum(wave[:,3]+storage-wave[0,3]-storage[0]-wave[:,5]+wave[:,6])
    need(drift<1e-12,'sampled global inventory')
    errors=[]
    for site,_,_ in c['sites']:
        for kind,floor in (('P',1.),('Q',1e-10),('A',1e-10)):
            x=wave[:,wh.index(site+'_'+kind)]
            if kind=='A':need(np.all(x>0),'nonpositive area')
            a=x.reshape(cycles,SAMPLES+1)[-3:]
            errors.extend(np.linalg.norm(a[1:]-a[:-1],axis=1)/np.maximum(np.linalg.norm(a[:-1],axis=1),floor*math.sqrt(SAMPLES+1)))
    periodic=float(max(errors));need(math.isfinite(periodic) and periodic<1e-3,'periodic sample gate')
    return {'accepted_windows':off,'maxima':maxima,'min_cfl_margin':margin,'sample_global_drift_m3':drift,
            'periodicity_worst_relative_l2':periodic,'windows_sha256':hsh.hexdigest()}

def compare(a,b,T,column):
    for x in (a,b):
        need(x[0,0]==0. and x[-1,0]==T and np.all(np.diff(x[:,0])>0),'incomplete phase coverage')
    t=np.union1d(a[:,0],b[:,0]);e=np.interp(t,b[:,0],b[:,column])-np.interp(t,a[:,0],a[:,column])
    u,v=e[:-1],e[1:];h=np.diff(t)
    return {'rmse_si':float(np.sqrt(np.sum(h*(u*u+u*v+v*v)/3)/T)),
            'integral_error_si_s':float(np.sum(h*(u+v)/2)), 'linf_si':maximum(e)}

def convergence(cm,mf,limit,floor):
    order=math.log2(cm/mf) if cm>floor and mf>floor else None
    need(mf<=limit and (max(cm,mf)<=floor or (order is not None and order>=.5)),'refinement gate')
    return {'coarse_medium_rmse_si':cm,'medium_fine_rmse_si':mf,'apparent_order':order,
            'both_below_roundoff_floor':max(cm,mf)<=floor}

def review(path,author,b):
    c=CASES[b];T=c['T'];need(file_sha(path)==c['archive_sha'],'wrong original native artifact bytes')
    inlet,reference,names,gates,metadata=author_data(author,b,c)
    hashes={}
    with zipfile.ZipFile(path) as z:
        safe_members(z,12*1024**3)
        prefix=[p for p in ('','evidence/') if p+'plan.json' in z.namelist()]
        need(len(prefix)==1,'unexpected artifact root');prefix=prefix[0]
        def read(n,digest=None):
            a=z.read(prefix+n);hashes[n]=sha(a)
            need(digest is None or hashes[n]==digest,'member hash mismatch: '+n)
            return a
        plan=js(read('plan.json',c['plan_sha']));pins=dict(PINS,coupling=c['coupling'])
        need(plan['benchmark']==b and plan['period_s']==T and plan['source_revisions']==pins and
             set(plan['levels'])==set(LEVELS) and re.fullmatch('[0-9a-f]{64}',plan['executable_sha256']), 'wrong registered plan')
        for n,raw in metadata.items():need(read('author-'+n)==raw,'author metadata differs')
        need(hashes['author-derived.provenance.json']==plan['author_provenance_sha256'],'author provenance mismatch')
        refmap=js(read('reference_mapping.json',plan['reference_mapping_sha256']))
        need(refmap['source_archive_sha256']==DERIVED_SHA and refmap['reference_sha256']==plan['reference_sha256'] and
             [(x['site'],x['sha256']) for x in refmap['source_members']]==[(s,d) for s,_,d in c['refs']], 'reference source binding')
        same(array(read('reference.csv',plan['reference_sha256']),names),reference,1e-10,'independent author reference')
        qual=js(read('qualification.json'));need(qual['benchmark']==b and qual['status']=='pass' and
             qual['plan_sha256']==c['plan_sha'] and qual['literature_audit_sha256']==c['audit_sha'] and
             set(qual['runs'])==set(LEVELS) and all(x=={'solver_exit':0,'grid_status':'pass','paper_status':'pass'} for x in qual['runs'].values()),'original CI result binding')
        audit=js(read('literature_audit.json',c['audit_sha']));need(audit['status']=='pass','original literature gate failed')
        if b==3:
            prior=js(read('prior/plan.json','a7712b9da2da8fbb99eecdf78b46e45664c2d4b95fae7cc30c9eff25addbfc4d'))
            q=js(read('prior/qualification.json','046252d776830f4cdcbcc9cc09dd2e57928b7e40bf5a7f1263e13846514fede9'))
            need(plan['recovery']['archive_sha256']==FAILED_SHA and q['status']=='fail' and
                 plan['channels']==prior['channels'] and plan['reference_sha256']==prior['reference_sha256'],'B3 recovery identity')
            for l in LEVELS:
                a=copy.deepcopy(plan['levels'][l]);a.pop('effective_sha256')
                old=copy.deepcopy(prior['levels'][l]);old.pop('effective_sha256')
                need(a==old,'B3 physical inputs or resolution changed')
        suite=js(read('suite.json'))
        need(suite['schema']==2 and suite['source_revisions']==pins and suite['channels']==plan['channels'] and
             suite['invariant_configuration']['sha256']==c['plan_sha'] and set(suite['runs'])==set(LEVELS),'suite identity')
        channels={x['name']:x for x in plan['channels']}
        need(len(channels)==len(plan['channels']) and list(channels)==names[1:],'channel identity')
        for name,(limit,floor) in gates.items():
            expected={'rmse_si':limit}
            if name.endswith('_Q'):expected['integral_error_si_s']=limit*T
            actual=channels[name]['reference_limits']
            need(set(actual)==set(expected) and all(math.isclose(actual[k],v,rel_tol=1e-14,abs_tol=0.) for k,v in expected.items()),'reference gate changed')
            for axis in ('space','time'):
                l=channels[name]['refinement_limits'][axis]
                need(set(l)=={'min_order','max_fine_medium_rmse_si','roundoff_rmse_si'} and l['min_order']==.5 and
                     l['roundoff_rmse_si']==floor and math.isclose(l['max_fine_medium_rmse_si'],limit,rel_tol=1e-14),'refinement gate changed')
        results={};curves={}
        for level,(sf,n) in LEVELS.items():
            i='inputs/'+level+'/';r='runs/'+level+'/';lp=plan['levels'][level];sr=suite['runs'][level]
            net,case=expected_inputs(c,sf,n)
            need(lp['dt_s']==T/n and lp['mesh_scale']==sf and sr['dt_s']==T/n and sr['mesh_scale']==sf,'registered resolution')
            eff=js(read(i+'effective.json',lp['effective_sha256']))
            need(eff['case']==case and eff['network']==net and eff['source_revisions']==pins and
                 eff['executable_sha256']==plan['executable_sha256'] and eff['mapping_sha256']==lp['mapping_sha256'] and
                 eff['inflow_sha256']==lp['input_sha256']['inflow.dat'],'wrong effective physics or provenance')
            mapping=js(read(i+'mapping.json',lp['mapping_sha256']))
            need(mapping['generated_inputs']==lp['input_sha256'] and set(lp['input_sha256'])=={'network.yaml','case.yaml','inflow.dat'},'input binding')
            for name,d in lp['input_sha256'].items():
                data=read(i+name,d);need(read(r+name)==data,'native input differs')
                if name=='network.yaml':need(yaml.safe_load(data)==net,'network physics')
                if name=='case.yaml':need(yaml.safe_load(data)==case,'case physics')
                if name=='inflow.dat':same(array(data,delimiter=None),inlet,1e-15,'Fourier inlet')
            ev=sr['native_evidence']
            need(ev['exit_code']==0 and ev['effective_configuration']['sha256']==lp['effective_sha256'],'native execution receipt')
            read('runs/'+level+'.log',ev['execution_log']['sha256'])
            mesh=read(r+'mesh.csv',ev['mesh']['sha256']).decode('ascii').splitlines()
            need(mesh[0]=='vessel,cell,x_m','mesh header')
            actual={}
            for row in mesh[1:]:
                v,j,x=row.split(',');a=actual.setdefault(v,[]);need(j==str(len(a)),'mesh cell order');a.append(float(x))
            need(set(actual)=={x['label'] for x in net['network']},'mesh vessel identity')
            for v in net['network']:
                same(actual[v['label']],(np.arange(v['M'])+.5)*(v['L']/v['M']),v['L']*1e-12,'native cell centres')
            wave_raw=read(r+'waveforms.csv');wh=wave_raw.split(b'\n',1)[0].strip().decode('ascii').split(',')
            wave=array(wave_raw,wh)
            result=audit_windows(z,prefix+r+'coupling_windows.csv',c,n,inlet,wave,wh)
            hashes[r+'coupling_windows.csv']=result['windows_sha256']
            grid=js(read(r+'grid_mass_audit.json'));paper=js(read(r+'paper_audit.json'))
            need(grid['status']=='pass' and grid['windows_sha256']==result['windows_sha256'] and
                 grid['mesh_sha256']==hashes[r+'mesh.csv'] and grid['accepted_steps']==result['accepted_windows'] and
                 grid['limits']==LIMITS and paper['pass'] is True and paper['raw_sha256']==hashes[r+'waveforms.csv'],'CI raw evidence receipt binding')
            last=wave[-(SAMPLES+1):][:,[wh.index(x) for x in names]].copy();last[0,0]=0.;last[-1,0]=T
            need(np.array_equal(last,array(read(r+'comparison.csv',sr['sha256']),names)),'exported comparison not native final beat')
            curves[level]=last;results[level]=dict(result,cells=sum(v['M'] for v in net['network']),dt_s=T/n,mesh_sha256=hashes[r+'mesh.csv'])
            print(level,'independent native ledger and waveform pass',flush=True)
        need(len({results[k]['mesh_sha256'] for k in ('space_coarse','space_medium','fine')})==3 and
             results['fine']['mesh_sha256']==results['time_coarse']['mesh_sha256']==results['time_medium']['mesh_sha256'],'actual spatial/temporal separation')
        metrics={}
        for j,name in enumerate(names[1:],1):
            limit,floor=gates[name];fine=compare(reference,curves['fine'],T,j)
            need(fine['rmse_si']<=limit and (not name.endswith('_Q') or abs(fine['integral_error_si_s'])<=limit*T),'independent FVM gate')
            axes={}
            for axis in ('space','time'):
                cm=compare(curves[axis+'_coarse'],curves[axis+'_medium'],T,j)['rmse_si']
                mf=compare(curves[axis+'_medium'],curves['fine'],T,j)['rmse_si']
                axes[axis]=convergence(cm,mf,limit,floor)
            metrics[name]={'fine_reference_metrics':fine,'refinement':axes,'rmse_limit_si':limit}
    return dict(schema=1,status='pass',benchmark=b,source_run_id=c['run'],artifact_id=c['artifact'],
                archive_sha256=c['archive_sha'],author_archive_sha256=AUTHOR_SHA,source_revisions=pins,
                declared_executable_sha256=plan['executable_sha256'],input_sha256=hashes,levels=results,
                limits=LIMITS,channels=metrics,total_accepted_windows=sum(x['accepted_windows'] for x in results.values()),
                scope='independent archive replay: fixed macro clocks, mesh, RCR, conservation, original FVM P/Q and sampled periodicity; no new native solve, substep counters, DCG/3D/radius or common-version clinical qualification')

def self_test():
    # Manufactured two-terminal row: exact SI backward Euler and signed exchanges.
    loads=[(2e7,1e8,1e-8),(3e7,2e8,2e-8)];h=.001;ports=[]
    for (Rp,Rd,C),p in zip(loads,(1000.,-50.)):
        old=0.;new=(h*p/Rp)/(C+h*(1/Rp+1/Rd))
        q0=h*(p-new)/Rp;ext=-h*new/Rd;dv=C*new
        ports.extend((p,old,new,dv,ext,q0,-q0))
    flow=ports[5]+ports[12]
    w=np.array([[1,1,0,h,2*h,flow,flow,1e-3,1e-3]+ports])
    r,combined,_,_,_=residuals(w,np.array([flow]),loads)
    need(all(r[k]<=LIMITS[k] for k in r) and maximum(combined)<1e-15,'analytic RCR fixture')
    bad=w.copy();bad[0,14]+=1e-8
    r,_,_,_,_=residuals(bad,np.array([flow]),loads)
    need(r['rcr_port_m3']>LIMITS['rcr_port_m3'] and r['junction_m3']>LIMITS['junction_m3'],'corrupt exchange accepted')
    a=np.array([[0.,0.],[1.,0.]]);b=np.array([[0.,0.],[1.,1.]])
    need(abs(compare(a,b,1.,1)['rmse_si']-math.sqrt(1/3))<1e-15,'exact linear RMSE')
    need(convergence(4.,1.,2.,1e-12)['apparent_order']==2.,'order arithmetic')
    try:convergence(1.,2.,3.,1e-12)
    except ValueError:pass
    else:raise AssertionError('divergent sequence accepted')
    try:js(b'{"a":1,"a":2}')
    except ValueError:pass
    else:raise AssertionError('duplicate JSON accepted')
    print('manufactured two-terminal RCR, corrupted exchange, exact RMSE, convergence and JSON controls passed')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--self-test',action='store_true')
    p.add_argument('--benchmark',type=int,choices=(3,4))
    p.add_argument('--archive',type=pathlib.Path)
    p.add_argument('--author',type=pathlib.Path)
    p.add_argument('--receipt',type=pathlib.Path)
    a=p.parse_args()
    if a.self_test:
        self_test()
    else:
        need(all(x is not None for x in (a.benchmark,a.archive,a.author,a.receipt)),'benchmark, archive, author and receipt required')
        need(not a.receipt.exists() and not a.receipt.is_symlink(),'new receipt required')
        report=review(a.archive,a.author,a.benchmark)
        with a.receipt.open('x',encoding='utf-8') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
        print(json.dumps({k:v for k,v in report.items() if k!='input_sha256'},indent=2,allow_nan=False))
