#!/usr/bin/env python3
"""Independent offline review of original B2 external-Coupler trajectories.
Uses no EON solver or project auditor. Requires Python, numpy and PyYAML.
"""
import argparse
import ast
import copy
import hashlib
import io
import json
import math
import pathlib
import zipfile
import numpy as np
import yaml

RUN=49273332580
ARTIFACT=16746814823
ARCHIVE_SHA='d31c476a8931ce2b71977cbffe49a4d40de869d840eea92bfa341c2ad3470d6b'
AUTHOR_SHA='25fd615a0ef540d081328c760b1d2fe059f932816ac6a94eb16372c462404e5b'
SOURCE_MEMBER='Benchmark2_CommonCarotidArtery/NumData/FVM.txt'
MEMBER_SHA='8b84bcdbc91051950f2c88fd9bab665e61acbfc495d60845f3a9828e8b6e86fb'
LEVELS={'space_coarse':(8,32000),'space_medium':(16,32000),'fine':(32,32000),
        'time_coarse':(32,8000),'time_medium':(32,16000)}
T=1.1; CYCLES=12; SAMPLES=1000
RP=248750000.; RD=1869700000.; C=1.7529e-10
WINDOW='cycle,window,t0_s,t1_s,cfl_dt_s,requested_in_m3,actual_in_m3,v1_before_m3,v1_after_m3,pressure_pa_2,pc_before_pa_2,pc_after_pa_2,v0_delta_m3_2,external_m3_2,q0_m3_2,q1_m3_2'
WAVE='cycle,phase_s,t_s,volume_1d,load_storage,cumulative_in,cumulative_distal,mid_P,mid_Q,mid_A,pc_2'
LIMITS={'global_mass_m3':1e-12,'inlet_m3':2e-15,'junction_m3':2e-14,
        'native_mass_m3':2e-13,'rcr_distal_m3':2e-13,'rcr_port_m3':2e-13,
        'rcr_pressure_pa':.001,'rcr_storage_m3':2e-13}


def need(ok,message):
    if not ok: raise ValueError(message)


def sha(b):return hashlib.sha256(b).hexdigest()


def file_sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def array(b,header=None,delimiter=','):
    if header is not None:
        need(b.split(b'\n',1)[0].strip().decode('ascii')==header,'unexpected CSV header')
    a=np.loadtxt(io.BytesIO(b),delimiter=delimiter,skiprows=int(header is not None),ndmin=2)
    need(len(a)>0 and np.isfinite(a).all(),'missing or nonfinite numerical data')
    return a


def maximum(x):return float(np.max(np.abs(x)))


def same(a,b,tol,message):need(maximum(np.asarray(a)-np.asarray(b))<=tol,message)


def compare(a,b,column):
    """Exact error integral of piecewise-linear signals on the union grid."""
    for x in (a,b):
        need(x[0,0]==0. and x[-1,0]==T and np.all(np.diff(x[:,0])>0),'incomplete phase coverage')
    t=np.union1d(a[:,0],b[:,0]);x=np.interp(t,a[:,0],a[:,column]);y=np.interp(t,b[:,0],b[:,column])
    e=y-x;h=np.diff(t);u,v=e[:-1],e[1:]
    return {'rmse_si':float(np.sqrt(np.sum(h*(u*u+u*v+v*v)/3)/T)),
            'integral_error_si_s':float(np.sum(h*(u+v)/2)),
            'linf_si':maximum(e)}


def inlet_formula(raw):
    text=raw.decode('ascii');lines=[s.split('=',1)[1] for s in text.splitlines() if s.startswith('inflow=')]
    need(len(lines)==1,'missing original inlet expression');tree=ast.parse(lines[0],mode='eval')
    def visit(n,t):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float):return float(n.value)
        if isinstance(n,ast.Name) and n.id in ('PI','T','t'):return {'PI':math.pi,'T':T,'t':t}[n.id]
        if isinstance(n,ast.UnaryOp) and isinstance(n.op,(ast.UAdd,ast.USub)):
            return visit(n.operand,t)*(1 if isinstance(n.op,ast.UAdd) else -1)
        if isinstance(n,ast.BinOp):
            a,b=visit(n.left,t),visit(n.right,t)
            if isinstance(n.op,ast.Add):return a+b
            if isinstance(n.op,ast.Sub):return a-b
            if isinstance(n.op,ast.Mult):return a*b
            if isinstance(n.op,ast.Div):return a/b
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id=='sin' and len(n.args)==1 and not n.keywords:return np.sin(visit(n.args[0],t))
        raise ValueError('unsupported source expression')
    t=np.linspace(0,T,10001);return np.column_stack((t,visit(tree.body,t)*1e-6))


def author_data(path):
    need(file_sha(path)==AUTHOR_SHA,'wrong author artifact bytes')
    with zipfile.ZipFile(path) as z:
        with zipfile.ZipFile(io.BytesIO(z.read('derived.zip'))) as d:
            raw=d.read(SOURCE_MEMBER);need(sha(raw)==MEMBER_SHA,'wrong author member')
            a=array(raw,delimiter=None);lo,hi=8.8,9.9
            need(a.shape[1]==5 and a[0,0]<=lo<hi<=a[-1,0] and np.all(np.diff(a[:,0])>0),'author time coverage')
            t=np.r_[lo,a[(a[:,0]>lo)&(a[:,0]<hi),0],hi];p=t-lo;p[0]=0.;p[-1]=T
            ref=np.column_stack((p,np.interp(t,a[:,0],a[:,1])*1e3,np.interp(t,a[:,0],a[:,2])*1e-6))
            inlet=inlet_formula(d.read('Benchmark2_CommonCarotidArtery/inflow.txt'))
    return ref,inlet


def window_metrics(w,n,inlet):
    need(w.shape==(CYCLES*n,16),'wrong accepted window count')
    cycle,step,t0,t1,cfl,req,actual,v0,v1,p,old,new,dv,ext,q0,q1=w.T
    need(np.array_equal(cycle,np.repeat(np.arange(1,CYCLES+1),n)) and np.array_equal(step,np.tile(np.arange(1,n+1),CYCLES)),'invalid window identities')
    h=t1-t0;need(t0[0]==0 and np.array_equal(t0[1:],t1[:-1]) and np.all(h>0) and np.all(h<=.75*cfl),'invalid fixed clocks/CFL')
    same(t1,T*((cycle-1)+step/n),1e-13,'incorrect nominal endpoints')
    need(old[0]==0 and np.array_equal(v0[1:],v1[:-1]) and np.array_equal(old[1:],new[:-1]) and min(v0.min(),v1.min())>0,'discontinuous native state')
    expected=np.interp(np.fmod(t0+.5*h,T),inlet[:,0],inlet[:,1])*h
    pc=(C*old+h*p/RP)/(C+h*(1/RP+1/RD))
    m={'inlet_m3':max(maximum(req-expected),maximum(actual-expected)),
       'native_mass_m3':maximum(v1-v0-actual-q1),'junction_m3':maximum(q0+q1),
       'rcr_pressure_pa':maximum(new-pc),'rcr_port_m3':maximum(q0-h*(p-new)/RP),
       'rcr_distal_m3':maximum(ext+h*new/RD),'rcr_storage_m3':max(maximum(dv-C*(new-old)),maximum(dv-q0-ext)),
       'global_mass_m3':maximum(np.cumsum(v1-v0-actual+dv-ext))}
    need(all(m[k]<=v for k,v in LIMITS.items()),'independent native mass or RCR gate failed')
    return m,float(np.min(cfl/h))


def review(path,author):
    need(file_sha(path)==ARCHIVE_SHA,'wrong archived result bytes');ref,inlet=author_data(author)
    hashes={}
    with zipfile.ZipFile(path) as z:
        need(len(z.namelist())==len(set(z.namelist())) and sum(i.file_size for i in z.infolist())<2*1024**3,'ambiguous/oversized archive')
        def read(n):
            b=z.read(n);hashes[n]=sha(b);return b
        def js(n):return json.loads(read(n))
        def bound(n,expected):
            b=read(n);need(hashes[n]==expected,'digest mismatch '+n);return b
        plan=js('plan.json');need(plan['benchmark']==2 and plan['period_s']==T and set(plan['levels'])==set(LEVELS),'wrong plan')
        bound('author-derived.provenance.json',plan['author_provenance_sha256'])
        mapping=json.loads(bound('reference_mapping.json',plan['reference_mapping_sha256']));need(mapping['source_members'][0]['sha256']==MEMBER_SHA,'source binding mismatch')
        reg=array(bound('reference.csv',plan['reference_sha256']),'phase_s,mid_P,mid_Q')
        same(ref,reg,1e-10,'registered reference differs from independently mapped author data')
        suite=js('suite.json');need(suite['schema']==2 and suite['source_revisions']==plan['source_revisions'] and suite['channels']==plan['channels'],'suite plan mismatch')
        need(suite['invariant_configuration']['sha256']==hashes['plan.json'],'suite plan hash')
        channels={ch['name']:ch for ch in plan['channels']}
        need(set(channels)=={'mid_P','mid_Q'},'wrong observation set')
        pl=.01*maximum(ref[:,1]);ql=.02*maximum(ref[:,2]);
        need(channels['mid_P']['reference_limits']=={'rmse_si':pl} and channels['mid_Q']['reference_limits']=={'rmse_si':ql,'integral_error_si_s':ql*T},'changed reference limits')
        curves={};results={};invariants=None
        for level,(cells,n) in LEVELS.items():
            i='inputs/'+level+'/';r='runs/'+level+'/';lp=plan['levels'][level];sr=suite['runs'][level]
            eff=json.loads(bound(i+'effective.json',lp['effective_sha256']))
            need(eff['source_revisions']==plan['source_revisions'] and eff['executable_sha256']==plan['executable_sha256'],'effective source mismatch')
            case=eff['case'];net=eff['network'];v=net['network'][0]
            need(len(net['network'])==1 and v['label']=='cca' and v['M']==cells and v['L']==.126 and case['cycles']==CYCLES and case['samples_per_cycle']==SAMPLES and case['coupling_steps_per_cycle']==n and lp['dt_s']==T/n and lp['mesh_scale']==32//cells,'wrong registered resolution')
            need(case['loads']==[{'C':C,'Pc_initial':0.,'Pout':0.,'Rd':RD,'Rp':RP,'node':2}] and case['sites']==[{'location_m':.063,'name':'mid','vessel':'cca'}],'wrong RCR/site')
            invariant=copy.deepcopy(eff);invariant['network']['network'][0].pop('M');invariant['case'].pop('coupling_steps_per_cycle');invariant.pop('mapping_sha256')
            if invariants is None:invariants=invariant
            else:need(invariant==invariants,'physical settings changed across refinement')
            for name,hashval in lp['input_sha256'].items():
                b=bound(i+name,hashval);need(read(r+name)==b,'native input copy changed')
                if name=='inflow.dat':same(array(b,delimiter=None),inlet,1e-15,'inlet source mismatch')
                if name=='case.yaml':need(yaml.safe_load(b)==case,'effective case mismatch')
                if name=='network.yaml':need(yaml.safe_load(b)==net,'effective network mismatch')
            bound(i+'mapping.json',lp['mapping_sha256'])
            mesh=bound(r+'mesh.csv',sr['native_evidence']['mesh']['sha256']);lines=mesh.decode().splitlines()
            need(lines[0]=='vessel,cell,x_m' and len(lines)==cells+1,'actual mesh size')
            for j,line in enumerate(lines[1:]):
                name,k,x=line.split(',');need(name=='cca' and k==str(j) and math.isclose(float(x),(j+.5)*.126/cells,rel_tol=1e-12),'actual native coordinate mismatch')
            with z.open('runs/'+level+'.log') as f:loghash=hashlib.file_digest(f,'sha256').hexdigest()
            need(loghash==sr['native_evidence']['execution_log']['sha256'] and sr['native_evidence']['exit_code']==0,'execution log binding')
            hashes['runs/'+level+'.log']=loghash
            need(sr['native_evidence']['effective_configuration']['sha256']==lp['effective_sha256'],'suite config hash')
            w=array(read(r+'coupling_windows.csv'),WINDOW);m,cfl=window_metrics(w,n,inlet)
            a=array(read(r+'waveforms.csv'),WAVE);need(a.shape==(CYCLES*(SAMPLES+1),11),'sample count')
            need(np.array_equal(a[:,0],np.repeat(np.arange(1,CYCLES+1),SAMPLES+1)) and np.all(a[:,9]>0),'sample identity/area')
            phase=np.tile(np.linspace(0,T,SAMPLES+1),CYCLES);same(a[:,1],phase,1e-13,'sample phase grid');same(a[:,2],T*(a[:,0]-1)+phase,1e-13,'sample clock')
            idx=((a[:,0]-1)*n+np.tile(np.arange(SAMPLES+1)*(n//SAMPLES),CYCLES)).astype(int)
            same(a[:,3],np.r_[w[0,7],w[:,8]][idx],1e-19,'sample native inventory')
            same(a[:,10],np.r_[w[0,10],w[:,11]][idx],1e-9,'sample capacitor state')
            same(a[:,4],C*a[:,10],1e-18,'sample capacitor inventory')
            same(a[:,5],np.r_[0.,np.cumsum(w[:,6])][idx],1e-15,'sample inlet volume')
            same(a[:,6],np.r_[0.,np.cumsum(-w[:,13])][idx],1e-15,'sample distal volume')
            wave_drift=maximum(a[:,3]+a[:,4]-a[0,3]-a[0,4]-a[:,5]+a[:,6]);need(wave_drift<=1e-12,'sample global inventory')
            tail=a[-3*(SAMPLES+1):,7:10].reshape(3,SAMPLES+1,3);floors=np.array([1.,1e-10,1e-10]);err=float(np.max(np.linalg.norm(np.diff(tail,axis=0),axis=1)/np.maximum(np.linalg.norm(tail[:-1],axis=1),floors*math.sqrt(SAMPLES+1))))
            need(err<1e-3,'periodic convergence')
            last=a[-(SAMPLES+1):][:,[1,7,8]].copy();last[0,0]=0.;last[-1,0]=T
            archived=array(bound(r+'comparison.csv',sr['sha256']),'phase_s,mid_P,mid_Q');need(np.array_equal(last,archived),'comparison waveform not native final beat')
            curves[level]=last
            results[level]={'accepted_windows':len(w),'cells':cells,'dt_s':T/n,'min_cfl_margin':cfl,'maxima':m,'sample_global_drift_m3':wave_drift,'periodicity_worst_relative_l2':err,'mesh_sha256':hashes[r+'mesh.csv']}
            print(level,'independent native ledger and waveform pass',flush=True)
        need(len({results[k]['mesh_sha256'] for k in ('space_coarse','space_medium','fine')})==3 and results['fine']['mesh_sha256']==results['time_coarse']['mesh_sha256']==results['time_medium']['mesh_sha256'],'actual space/time mesh separation')
        metrics={}
        for col,name,lim,floor in ((1,'mid_P',pl,1e-8),(2,'mid_Q',ql,1e-15)):
            fine=compare(ref,curves['fine'],col);need(fine['rmse_si']<=lim and (col==1 or abs(fine['integral_error_si_s'])<=lim*T),'reference gate failed')
            axes={}
            for axis in ('space','time'):
                l=channels[name]['refinement_limits'][axis];need(l=={'min_order':.5,'max_fine_medium_rmse_si':lim,'roundoff_rmse_si':floor},'refinement limits changed')
                cm=compare(curves[axis+'_coarse'],curves[axis+'_medium'],col)['rmse_si'];mf=compare(curves[axis+'_medium'],curves['fine'],col)['rmse_si']
                need(cm>floor and mf>floor and mf<=lim and math.log2(cm/mf)>=.5,'refinement gate failed')
                axes[axis]={'coarse_medium_rmse_si':cm,'medium_fine_rmse_si':mf,'apparent_order':math.log2(cm/mf)}
            metrics[name]={'fine_reference_metrics':fine,'refinement':axes}
    return {'schema':1,'status':'pass','scope':'archived B2 external native 0D-1D RCR, FVM midpoint P/Q and actual spatial/macro-time grids; not current modified source qualification or independent internal-substep instrumentation',
            'source_run_id':RUN,'artifact_id':ARTIFACT,'archive_sha256':ARCHIVE_SHA,'author_archive_sha256':AUTHOR_SHA,'source_member_sha256':MEMBER_SHA,
            'source_revisions':plan['source_revisions'],'declared_executable_sha256':plan['executable_sha256'],'input_sha256':hashes,
            'total_accepted_windows':sum(x['accepted_windows'] for x in results.values()),'limits':LIMITS,'levels':results,'channels':metrics}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive',type=pathlib.Path);p.add_argument('author',type=pathlib.Path);p.add_argument('receipt',type=pathlib.Path);a=p.parse_args()
    need(not a.receipt.exists() and not a.receipt.is_symlink(),'new receipt required');report=review(a.archive,a.author)
    with a.receipt.open('x',encoding='utf-8') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'total_accepted_windows':report['total_accepted_windows'],'levels':report['levels'],'channels':report['channels']},indent=2))
