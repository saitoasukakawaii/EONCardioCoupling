#!/usr/bin/env python3
"""VAL-10c4b2a: independent short native arterial bifurcation FV ledger.

Actual diagnostic FV star states, scratch face fluxes and RHS are bound to
the globally accepted fields. Reuse the independent elastic-cell discrete
gradient algebra; do not call native solvers or infer missing face states.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import sys
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'tools'))
from fv_energy_math import cell,energy,pressure,self_test as cell_self_test

VESSELS={'aorta':(3,.06,.003,.0003,1,2),'artery1':(4,.08,.002324,.0002324,2,3),
         'artery2':(5,.10,.001897,.0001897,2,4)}
WINDOWS=16
RHO=1060.
CF=-22*math.pi*.004/RHO
HEADERS={
 'windows.csv':'window,t0_s,t1_s,cfl_s,full_newton,full_internal,volume_before_m3,volume_after_m3',
 'cells.csv':'window,vessel,cell,t0_s,t1_s,dx,rho,ref,beta,offset,cf,a0,q0,a1,q1,accepted_a,accepted_q,pred_a,pred_q,fa_l,fq_l,fa_r,fq_r,rhs_a,rhs_q',
 'faces.csv':'window,vessel,end,node,external,area,pressure,axial_flow,replay_in_m3,replay_work_j,accepted_in_m3,accepted_work_j,coupled_0d_in_m3'}
LIMITS={'coefficient':1e-8,'area_rhs_m2_s':1e-12,'momentum_rhs_m3_s2':1e-11,
 'area_update_m2':1e-15,'flow_update_m3_s':1e-14,'cell_energy_j':1e-12,
 'window_energy_j':4e-12,'boundary_pressure_pa':1e-5,'boundary_momentum_flux_m4_s2':1e-12,
 'boundary_volume_m3':2e-15,'outer_junction_m3':1e-15,'pressure_work_j':2e-12,
 'replay_volume_m3':1e-15,'replay_work_j':1e-12,'outer_interface_work_j':5e-11,
 'window_decomposition_j':5e-12,'fv_contraction_l1_j':2e-8,
 'acceptance_correction_l1_j':2e-7,'outer_interface_l1_j':2e-8,
 'storage_telescoping_j':2e-8,'accepted_inventory_m3':2e-15}
TERMS=('accepted_storage_delta_j','replay_storage_delta_j','boundary_contraction_j',
       'interior_contraction_j','source_contraction_j','sampled_friction_j',
       'pressure_work_j','kinetic_transport_j','flux_defect_j','source_difference_j',
       'acceptance_correction_j','contraction_residual_j')

def need(ok,message):
    if not ok:raise ValueError(message)

def num(s):
    x=float(s);need(math.isfinite(x),'nonfinite numerical evidence');return x

def integer(s):
    x=int(s);need(str(x)==s and x>=0,'noncanonical ledger identity');return x

def read(raw,name):
    r=csv.DictReader(io.StringIO(raw.decode('utf-8'),newline=''),strict=True)
    need(r.fieldnames==HEADERS[name].split(','),'wrong ledger schema '+name)
    out=[]
    for row in r:
        need(None not in row and None not in row.values(),'ragged ledger')
        out.append(row)
    return out

def indexed(raw):
    windows={};cells={};faces={}
    for r in read(raw['windows.csv'],'windows.csv'):
        k=integer(r['window']);need(k not in windows,'duplicate window')
        windows[k]={n:num(v) for n,v in r.items() if n!='window'}
    for r in read(raw['cells.csv'],'cells.csv'):
        k,n,i=integer(r['window']),r['vessel'],integer(r['cell'])
        key=(k,n,i);need(key not in cells,'duplicate cell')
        cells[key]={x:num(v) for x,v in r.items() if x not in ('window','vessel','cell')}
    for r in read(raw['faces.csv'],'faces.csv'):
        k,n,e=integer(r['window']),r['vessel'],r['end'];key=(k,n,e)
        need(key not in faces and e in ('in','out'),'duplicate/invalid face')
        f={x:num(r[x]) for x in ('area','pressure','axial_flow')}
        f.update(node=integer(r['node']),external=integer(r['external']))
        need(f['external'] in (0,1),'invalid external flag')
        cols=('replay_in_m3','replay_work_j','accepted_in_m3','accepted_work_j','coupled_0d_in_m3')
        if f['external']:f.update({x:num(r[x]) for x in cols})
        else:need(all(r[x]=='' for x in cols),'internal face falsely contains external coupling receipt')
        faces[key]=f
    need(set(windows)==set(range(1,WINDOWS+1)),'incomplete accepted windows')
    need(set(cells)=={(k,n,i) for k in windows for n,v in VESSELS.items() for i in range(v[0])},
         'incomplete vessel cells')
    need(set(faces)=={(k,n,e) for k in windows for n in VESSELS for e in ('in','out')},
         'incomplete actual star faces')
    return windows,cells,faces

def junction(faces,dt):
    """Out of vessel positive. Retain finite legacy mass/head defects."""
    need(len(faces)==3 and dt>0,'registered three-face junction')
    q=[sign*x['axial_flow'] for sign,x in faces]
    H=[x['pressure']/RHO+.5*(x['axial_flow']/x['area'])**2 for _,x in faces]
    scale=math.fsum(map(abs,q));mass=math.fsum(q);spread=max(H)-min(H)
    mass_tol=1e-12+1e-7*scale
    head_tol=1e-6+1e-7*max(map(abs,H))
    need(abs(mass)<=mass_tol and spread<=head_tol,'native junction mass/head bound')
    # Energy power entering vessels at the internal node, not a pressure-only
    # cancellation claim. Bound from actual mass residual and total-head spread.
    work=-dt*RHO*math.fsum(h*v for h,v in zip(H,q))
    bound=dt*RHO*(abs(H[0])*abs(mass)+spread*scale)
    need(abs(work)<=bound+1e-15,'junction energy identity bound')
    return dict(mass_m3_s=mass,head_spread_m2_s2=spread,mass_limit_m3_s=mass_tol,
                head_limit_m2_s2=head_tol,inward_energy_j=work,inward_energy_bound_j=bound,
                volume_into_vessels_m3=-dt*mass)

def audit(raw):
    need(set(raw)==set(HEADERS),'wrong evidence set')
    windows,cells,faces=indexed(raw)
    maxima=dict.fromkeys(LIMITS,0.)
    totals={n:dict.fromkeys(TERMS,0.) for n in VESSELS}
    initial={};previous={};last_t=None;iterations=0;nonzero=False
    peak_internal={n:0. for n in VESSELS}
    outer_l1={1:0.,3:0.,4:0.};internal_l1=internal_signed=internal_bound=0.
    internal_volume=0.;max_mass=max_head=0.;max_mass_ratio=max_head_ratio=0.
    contraction_l1=correction_l1=0.
    def measure(k,x):
        need(math.isfinite(x),'nonfinite residual');maxima[k]=max(maxima[k],abs(x))
    for k in range(1,WINDOWS+1):
        w=windows[k];t0,t1=w['t0_s'],w['t1_s'];dt=t1-t0
        need((last_t is None or t0==last_t) and dt>0 and w['cfl_s']>0
             and abs(dt-min(2e-5,.15*w['cfl_s']))<=16*math.ulp(t1),'actual fixed/CFL window')
        need(w['full_newton'].is_integer() and w['full_newton']>=0 and 0<=w['full_internal']<=1e-11,
             'full Newton acceptance')
        iterations+=int(w['full_newton']);last_t=t1
        internal=[];vb=[];va=[];outer=[]
        for name,(M,L,R,H,sn,tn) in VESSELS.items():
            dx=L/M;ref=math.pi*R*R;beta=700000.*H/(.75*R);offset=10000.
            group=[cells[k,name,i] for i in range(M)]
            left,right=(faces[k,name,e] for e in ('in','out'))
            contractions=[];accepted=[];corrections=[];friction=[]
            for i,x in enumerate(group):
                need((x['t0_s'],x['t1_s'])==(t0,t1),'cell clock mismatch')
                for field,value in (('dx',dx),('rho',RHO),('ref',ref),('beta',beta),('offset',offset),('cf',CF)):
                    measure('coefficient',x[field]-value)
                need(min(x['a0'],x['a1'],x['accepted_a'],x['pred_a'])>0,'nonpositive cell area')
                need(abs(x['a1']-x['accepted_a'])<=1e-15+2e-8*max(abs(x['a1']),abs(x['accepted_a']))
                     and abs(x['q1']-x['accepted_q'])<=1e-13+2e-8*max(abs(x['q1']),abs(x['accepted_q'])),
                     'diagnostic/accepted endpoint mismatch')
                if k>1:need((x['a0'],x['q0'])==previous[name,i],'accepted state history discontinuity')
                else:initial[name,i]=(x['a0'],x['q0'])
                previous[name,i]=(x['accepted_a'],x['accepted_q'])
                if i:need((x['fa_l'],x['fq_l'])==(group[i-1]['fa_r'],group[i-1]['fq_r']),'interior flux mismatch')
                u=x['pred_q']/x['pred_a'];source=CF*u
                c=cell(dt,dx,RHO,ref,beta,offset,False,x['a0'],x['q0'],x['a1'],x['q1'],
                       x['fa_l'],x['fq_l'],x['fa_r'],x['fq_r'],source)
                measure('area_rhs_m2_s',x['rhs_a']-(x['fa_l']-x['fa_r'])/dx)
                measure('momentum_rhs_m3_s2',x['rhs_q']-((x['fq_l']-x['fq_r'])/dx+source))
                measure('area_update_m2',c['area_residual']);measure('flow_update_m3_s',c['flow_residual'])
                measure('cell_energy_j',c['energy_residual'])
                def E(a,q):return dx*energy(a,q,ref,beta,offset,RHO,False)
                E0,Er,Ea=E(x['a0'],x['q0']),E(x['a1'],x['q1']),E(x['accepted_a'],x['accepted_q'])
                accepted.append(Ea-E0);corrections.append(Ea-Er);contractions.append(c)
                friction.append(-dt*dx*RHO*CF*u*u);vb.append(dx*x['a0']);va.append(dx*x['accepted_a'])
            pwork=[];kinetic=[]
            for face,node,sign,flow,momentum in ((left,sn,1.,group[0]['fa_l'],group[0]['fq_l']),
                                                  (right,tn,-1.,group[-1]['fa_r'],group[-1]['fq_r'])):
                need(face['node']==node and face['external']==int(node!=2) and face['area']>0,'star topology identity')
                a,p,q=face['area'],face['pressure'],face['axial_flow']
                need(q==flow,'star flow not the actual numerical mass flux')
                measure('boundary_pressure_pa',p-pressure(a,ref,beta,offset,False))
                measure('boundary_momentum_flux_m4_s2',momentum-q*q/a-beta*a**1.5/(3*RHO*math.sqrt(ref)))
                c=math.sqrt(beta*math.sqrt(a/ref)/(2*RHO))
                need(abs(q/a)<c,'supercritical endpoint')
                v=sign*dt*q;pw=p*v;kw=.5*RHO*(q/a)**2*v
                pwork.append(pw);kinetic.append(kw)
                if node==2:
                    internal.append((-sign,face))
                    peak_internal[name]=max(peak_internal[name],abs(q)*dt)
                else:
                    measure('boundary_volume_m3',face['replay_in_m3']-v)
                    measure('pressure_work_j',face['replay_work_j']-pw)
                    measure('replay_volume_m3',face['replay_in_m3']-face['accepted_in_m3'])
                    measure('replay_work_j',face['replay_work_j']-face['accepted_work_j'])
                    measure('outer_junction_m3',face['accepted_in_m3']+face['coupled_0d_in_m3'])
                    mismatch=face['accepted_work_j']+p*face['coupled_0d_in_m3']
                    measure('outer_interface_work_j',mismatch);outer_l1[node]+=abs(mismatch)
                    outer.append(face['accepted_in_m3'])
                    nonzero=nonzero or abs(v)>1e-14
            boundary=contractions[0]['left']-contractions[-1]['right']
            interior=math.fsum(contractions[i]['left']-contractions[i-1]['right'] for i in range(1,M))
            source=math.fsum(x['source'] for x in contractions)
            dr=math.fsum(x['energy_change'] for x in contractions)
            residual=dr-boundary-interior-source;measure('window_energy_j',residual)
            contraction_l1+=abs(residual);correction_l1+=math.fsum(map(abs,corrections))
            da,corr,diss,pw,kw=map(math.fsum,(accepted,corrections,friction,pwork,kinetic))
            defect=pw+kw-boundary-interior;source_delta=source+diss
            measure('window_decomposition_j',da-(pw+kw-diss-defect+source_delta+corr+residual))
            for term,val in zip(TERMS,(da,dr,boundary,interior,source,diss,pw,kw,defect,source_delta,corr,residual)):
                totals[name][term]+=val
        j=junction(internal,dt);internal_signed+=j['inward_energy_j'];internal_l1+=abs(j['inward_energy_j'])
        internal_bound+=j['inward_energy_bound_j'];internal_volume+=j['volume_into_vessels_m3']
        max_mass=max(max_mass,abs(j['mass_m3_s']));max_head=max(max_head,j['head_spread_m2_s2'])
        max_mass_ratio=max(max_mass_ratio,abs(j['mass_m3_s'])/j['mass_limit_m3_s'])
        max_head_ratio=max(max_head_ratio,j['head_spread_m2_s2']/j['head_limit_m2_s2'])
        measure('accepted_inventory_m3',math.fsum(vb)-w['volume_before_m3'])
        measure('accepted_inventory_m3',math.fsum(va)-w['volume_after_m3'])
        # No artificial exact internal cancellation: the measured numerical
        # node volume defect is retained in the volume reconciliation.
        measure('accepted_inventory_m3',(math.fsum(va)-math.fsum(vb))-math.fsum(outer)-j['volume_into_vessels_m3'])
    need(iterations>0 and nonzero,'trivial diagnostic run')
    need(min(peak_internal.values())>1e-14,'insufficient transport on an internal leg')
    measure('fv_contraction_l1_j',contraction_l1);measure('acceptance_correction_l1_j',correction_l1)
    for v in outer_l1.values():measure('outer_interface_l1_j',v)
    for name,(M,L,R,H,_,__) in VESSELS.items():
        dx=L/M;ref=math.pi*R*R;beta=700000.*H/(.75*R)
        direct=math.fsum(dx*(energy(*previous[name,i],ref,beta,10000.,RHO,False)-
                              energy(*initial[name,i],ref,beta,10000.,RHO,False)) for i in range(M))
        measure('storage_telescoping_j',direct-totals[name]['accepted_storage_delta_j'])
        totals[name]['endpoint_storage_delta_j']=direct
    failed=[k for k,v in LIMITS.items() if maxima[k]>v]
    return dict(schema=1,status='pass' if not failed else 'fail',failed=failed,
                scope='short 3-vessel native full-field arterial internal-junction FV evidence; not whole-beat or conservative-policy/clinical qualification',
                accepted_windows=WINDOWS,newton_iterations=iterations,limits=LIMITS,maxima=maxima,vessels=totals,
                internal_junction=dict(peak_absolute_window_volume_m3=peak_internal,max_mass_m3_s=max_mass,max_head_spread_m2_s2=max_head,
                    max_mass_limit_ratio=max_mass_ratio,max_head_limit_ratio=max_head_ratio,
                    signed_volume_into_vessels_m3=internal_volume,signed_energy_j=internal_signed,
                    energy_l1_j=internal_l1,energy_bound_sum_j=internal_bound),
                outer_interface_l1_j=outer_l1,input_sha256={k:hashlib.sha256(v).hexdigest() for k,v in raw.items()})

def faults(raw):
    def alter(name,column,value,idx=1):
        a=list(csv.reader(io.StringIO(raw[name].decode())))
        a[idx][a[0].index(column)]=value
        out=io.StringIO();csv.writer(out).writerows(a)
        return dict(raw,**{name:out.getvalue().encode()})
    rr=read(raw['faces.csv'],'faces.csv')
    inner=1+next(i for i,r in enumerate(rr) if r['external']=='0')
    cases=[alter('faces.csv','node','99',inner),alter('faces.csv','axial_flow','1',inner),
           alter('faces.csv','pressure','1',inner),alter('faces.csv','external','1',inner),
           alter('cells.csv','fq_l','1'),alter('cells.csv','accepted_a','1'),
           dict(raw,**{'faces.csv':b'\n'.join(raw['faces.csv'].splitlines()[:-1])+b'\n'})]
    for bad in cases:
        try:r=audit(bad)
        except (ValueError,KeyError,IndexError,OverflowError):continue
        need(r['status']=='fail','damaged evidence passed')
    return len(cases)

def self_test():
    cell_self_test()
    fs=[(1.,{'area':3e-5,'pressure':10000.,'axial_flow':3e-6}),
        (-1.,{'area':1e-5,'pressure':10000.,'axial_flow':1e-6}),
        (-1.,{'area':2e-5,'pressure':10000.,'axial_flow':2e-6})]
    r=junction(fs,1e-4);need(abs(r['mass_m3_s'])<1e-20 and abs(r['inward_energy_j'])<1e-15,'exact manufactured head/mass fixture')
    for key,value in (('axial_flow',1e-3),('pressure',12000.)):
        b=[(s,dict(f)) for s,f in fs];b[1][1][key]=value
        try:junction(b,1e-4)
        except ValueError:continue
        raise AssertionError('bad junction accepted')
    print('manufactured junction energy identity and mass/head refusal controls passed')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--self-test',action='store_true')
    p.add_argument('raw',type=pathlib.Path,nargs='?');p.add_argument('receipt',type=pathlib.Path,nargs='?');a=p.parse_args()
    if a.self_test:self_test()
    else:
        need(a.raw is not None and a.receipt is not None and not a.receipt.exists() and not a.receipt.is_symlink(),'raw and new receipt required')
        raw={n:(a.raw/n).read_bytes() for n in HEADERS};r=audit(raw)
        if r['status']=='pass':r['fault_injections_rejected']=faults(raw)
        with a.receipt.open('x',encoding='utf-8') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
        print(json.dumps(r,indent=2,sort_keys=True,allow_nan=False))
        raise SystemExit(0 if r['status']=='pass' else 1)
