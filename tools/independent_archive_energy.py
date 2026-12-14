#!/usr/bin/env python3
"""Independent energy receipt for the pinned synthetic ideal-valve native beat.
No production solver or production audit imports. All pressures/volumes are
converted from mmHg/mL to SI. Not an FV energy or periodicity qualification.
"""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

PA, ML = 133.322387415, 1e-6
C = PA * ML
HEART = ((0,1,.03,True),(1,4,.03,True),(2,3,.03,True),(3,5,.03,True),
         (5,0,.15,False),(4,6,.1,False),(7,2,.1,False))
BED = ((0,1,.1,False),(1,2,1.,False),(2,3,.1,False))
BED_E = (0.,.3,.1,0.)
PREFIXES = ('full_', 'reduced_')
VECTORS = (('p',4),('q',8),('work',4),('hp',8),('hv',8),('hq',7),
           ('bp',4),('bv',4),('bq',3),('a',8),('f',8))
SCALARS = ('native_volume','heart_external','bed_external')
HEADER = ['k','t0','t1','maxdt_full','maxdt_reduced','newton','internal','restart']
for prefix in PREFIXES:
    HEADER += [f'{prefix}{key}_{i}' for key,n in VECTORS for i in range(n)]
    HEADER += [prefix+key for key in SCALARS]
# Retain VAL-08e3a tolerances. The interface L1 extension uses the existing
# cumulative interface tolerance for EACH interface (no cancellation in time).
LIMITS = {'step_0d_balance_j':2e-9,'cumulative_0d_balance_j':2e-7,
          'storage_identity_j':5e-10,'branch_work_j':5e-10,
          'interface_work_j':5e-11,'interface_l1_j':2e-8,
          'cumulative_interface_work_j':2e-8,'node_mass_m3':2e-15,
          'port_exchange_m3':2e-15,'native_work_j':2e-12,
          'total_inventory_drift_m3':2e-10,'fv_inventory_m3':2e-15,
          'junction_m3':1e-15,'pressure_law_mmhg':1e-8,
          'port_pressure_mmhg':1e-8,'branch_flow_ml_s':1e-7,
          'native_inventory_m3':2e-15,'external_supply_m3':1e-15}
TERMS = ('storage_delta_j','active_input_j','be_dissipation_j',
         'resistive_dissipation_j','port_work_j','energy_residual_j')


def elastance(t):
    T = .8
    x = t % T
    tv = .714*(-.33*T*T+.69*T+.029)
    ta = .6*tv
    tau = (30.2*math.exp(-75./81.2)+31.4)*.001
    age = (x-(T-ta-.05)) % T
    atr = .5*(1-math.cos(math.pi*age/ta)) if age<2*ta else 0.
    theta = math.pi*x/tv
    vent = (.5*(1-math.cos(theta))+math.exp(-(T-tv)/tau)*math.cos(theta/2)
            if x<=tv else math.exp(-(x-tv)/tau))
    return (.15+.1*atr,.12+1.5*vent,.12+.08*atr,.1+.5*vent,.8,.2,0.,0.)


def audit(data, original):
    digest = hashlib.sha256(data).hexdigest()
    if original.get('status')!='pass' or original.get('sha256')!=digest:
        raise ValueError('original passing receipt must match CSV SHA-256')
    rd = csv.DictReader(io.StringIO(data.decode('utf-8')))
    if rd.fieldnames != HEADER:
        raise ValueError('unexpected CSV schema')
    maxima = dict.fromkeys(LIMITS,0.)
    totals = {p:{d:{term:[] for term in TERMS} for d in ('heart','bed')} for p in PREFIXES}
    interface = {p:[[] for _ in range(4)] for p in PREFIXES}
    first, previous = {},{}
    last = None
    count = 0
    restart = 0
    def measure(key,v):
        if not math.isfinite(v):
            raise ValueError('nonfinite reconstruction')
        maxima[key] = max(maxima[key],abs(v))
    for k,row in enumerate(rd):
        if None in row or any(v is None for v in row.values()) or row['k']!=str(k):
            raise ValueError('ragged or unordered row')
        z={n:float(row[n]) for n in HEADER[1:]}
        if not all(map(math.isfinite,z.values())):
            raise ValueError('nonfinite input')
        t0,t1=z['t0'],z['t1']
        dt=t1-t0
        if min(z['maxdt_full'],z['maxdt_reduced'])<=0.:
            raise ValueError('nonpositive CFL bound')
        if not k:
            if t0!=.8 or t1!=.8 or z['restart']!=0.:
                raise ValueError('wrong initial row')
        else:
            if t0!=last or not (0.<dt<=.0008+1e-15 and t1<=1.6) or t0<1.2<t1:
                raise ValueError('wrong time grid')
            if dt>.4*min(z['maxdt_full'],z['maxdt_reduced'])+1e-15 or z['restart']!=int(t0==1.2):
                raise ValueError('wrong CFL/restart receipt')
            if not (0<=z['newton']<=24 and z['newton']==int(z['newton']) and 0<=z['internal']<=1e-11):
                raise ValueError('invalid nonlinear receipt')
            restart+=int(z['restart'])
        for prefix in PREFIXES:
            x={key:[z[f'{prefix}{key}_{i}'] for i in range(n)] for key,n in VECTORS}
            if min(x['a'])<=0.:
                raise ValueError('nonpositive FV area')
            fv=.025*math.fsum(x['a'])
            inv=ML*(math.fsum(x['hv'])+math.fsum(x['bv']))+fv
            measure('native_inventory_m3',fv-z[prefix+'native_volume'])
            measure('external_supply_m3',z[prefix+'heart_external'])
            measure('external_supply_m3',z[prefix+'bed_external'])
            if not k:
                if any(x['q']) or any(x['work']):
                    raise ValueError('initial nonzero port ledger')
                first[prefix]=inv
            measure('total_inventory_drift_m3',inv-first[prefix])
            for name,d,e0,e1,edges,ports,junctions,vols in (
                ('heart','h',elastance(t0),elastance(t1),HEART,(6,7),(0,3),x['q'][:2]),
                ('bed','b',BED_E,BED_E,BED,(0,3),(1,2),x['q'][6:])):
                p,v,q=x[d+'p'],x[d+'v'],x[d+'q']
                outward=[0.]*len(v)
                for (i,j,r,diode),f in zip(edges,q):
                    dp=p[i]-p[j]
                    if diode and (f<0. or (dp<=0. and f!=0.)):
                        raise ValueError('invalid diode flow')
                    measure('branch_flow_ml_s',f-(max(0.,dp/r) if diode else dp/r))
                    outward[i]+=f;outward[j]-=f
                delta,active,num,loss=[],[],[],[]
                for i,(a,b,vol) in enumerate(zip(e0,e1,v)):
                    if b==0.:
                        if vol!=0.:
                            raise ValueError('pressure port stores volume')
                        continue
                    if vol<0.:
                        raise ValueError('negative chamber volume')
                    measure('pressure_law_mmhg',p[i]-b*(vol-20.))
                    if k:
                        old=previous[prefix][d+'v'][i]
                        u0,u1=old-20.,vol-20.
                        du=.5*C*(b*u1*u1-a*u0*u0)
                        act=.5*C*(b-a)*u0*u0
                        be=.5*C*b*(vol-old)**2
                        measure('storage_identity_j',du-act+be-C*p[i]*(vol-old))
                        measure('node_mass_m3',ML*(vol-old+dt*outward[i]))
                        delta.append(du);active.append(act);num.append(be)
                for i,j,ex in zip(ports,junctions,vols):
                    measure('port_pressure_mmhg',p[i]-x['p'][j]/PA)
                    if k:
                        measure('port_exchange_m3',ex-dt*ML*outward[i])
                if k:
                    for (i,j,r,_),f in zip(edges,q):
                        diss=C*dt*r*f*f
                        measure('branch_work_j',diss-C*dt*(p[i]-p[j])*f)
                        loss.append(diss)
                    w=math.fsum(x['p'][j]*ex for j,ex in zip(junctions,vols))
                    du,act,be,rdiss=map(math.fsum,(delta,active,num,loss))
                    residual=du-act+be+rdiss-w
                    measure('step_0d_balance_j',residual)
                    for term,value in zip(TERMS,(du,act,be,rdiss,w,residual)):
                        totals[prefix][name][term].append(value)
            if k:
                measure('fv_inventory_m3',fv-.025*math.fsum(previous[prefix]['a'])-math.fsum(x['q'][2:6]))
                for j,idx in enumerate((0,6,7,1)):
                    measure('junction_m3',x['q'][idx]+x['q'][2+j])
                    measure('native_work_j',x['work'][j]-x['p'][j]*x['q'][2+j])
                    error=x['p'][j]*x['q'][idx]+x['work'][j]
                    measure('interface_work_j',error)
                    interface[prefix][j].append(error)
            previous[prefix]=x
        last=t1
        count=k
    if last!=1.6 or count!=original.get('windows') or count<1000 or restart!=1:
        raise ValueError('incomplete beat evidence')
    result={}
    for prefix in PREFIXES:
        domains={d:{term:math.fsum(v) for term,v in q.items()} for d,q in totals[prefix].items()}
        for r in domains.values():
            measure('cumulative_0d_balance_j',r['energy_residual_j'])
        signed=[math.fsum(v) for v in interface[prefix]]
        l1=[math.fsum(map(abs,v)) for v in interface[prefix]]
        for error in l1:
            measure('interface_l1_j',error)
        measure('cumulative_interface_work_j',math.fsum(signed))
        result[prefix[:-1]]={'domains':domains,'interface_signed_j':signed,'interface_l1_j':l1}
    failures=[key for key,v in maxima.items() if v>LIMITS[key]]
    return {'schema':1,'status':'fail' if failures else 'pass','failed':failures,'sha256':digest,
            'windows':count,'restart_replayed':restart,'scope':'synthetic held-pressure ideal-valve BE/FV beat: 0D energy and interface work only',
            'native_1d_energy_closure':'not_qualified','periodic_convergence':'not_qualified',
            'limits':LIMITS,'maxima':maxima,'trajectories':result}


def main():
    if len(sys.argv)!=4:
        raise SystemExit('usage: independent_archive_energy.py beat.csv original_receipt.json output.json')
    data=pathlib.Path(sys.argv[1]).read_bytes()
    original=json.loads(pathlib.Path(sys.argv[2]).read_text())
    report=audit(data,original)
    pathlib.Path(sys.argv[3]).write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(report['maxima'],indent=2,sort_keys=True))
    raise SystemExit(0 if report['status']=='pass' else 1)

if __name__=='__main__':
    main()
