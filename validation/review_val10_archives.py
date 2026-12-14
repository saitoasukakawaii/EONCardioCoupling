#!/usr/bin/env python3
"""Offline independent review of three existing native validation archives.
No production solver, original verifier, or prior PASS decision is imported.
Scope: the pinned synthetic baselines; not a published-case reproduction.
"""
import argparse
import csv
import hashlib
import io
import json
import math
import pathlib
import zipfile
from collections import Counter, defaultdict
from itertools import groupby

SOURCES = {
    "periodic": (49270851106, 16741718630, "e990b305fc78d09484d6823fb0b062117988719687413e7b5fe547e64fa6ecd4"),
    "territory": (49270851210, 16741969656, "fae02535babf2167efcc260617f0d999f1f5097628ebf4c0938097b2539ac9b1"),
    "refinement": (49270851169, 16743127761, "811f2a6095ade495a3a1034b9ad2887a651dd9a26d4f3799be53bd8d4077e24e"),
}
HEAD = "a31a345cfce6135bcccdbfac39b250f0f4947f4b"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def unique(pairs):
    d = {}
    for k, v in pairs:
        require(k not in d, "duplicate JSON key")
        d[k] = v
    return d


def finite(v):
    x = float(v)
    require(math.isfinite(x), "nonfinite evidence")
    return x


def close(a, b, tol=0.):
    return abs(a-b) <= tol + 32*max(math.ulp(a), math.ulp(b))


class Archive:
    def __init__(self, path, expected):
        raw = path.read_bytes()
        self.digest = sha(raw)
        require(self.digest == expected, "artifact ZIP digest mismatch")
        self.z = zipfile.ZipFile(io.BytesIO(raw))
        names = self.z.namelist()
        require(len(names) == len(set(names)) and sum(i.file_size for i in self.z.infolist()) < 128*1024**2,
                "ambiguous or oversized archive")
        self.hashes = {}

    def read(self, name):
        b = self.z.read(name)
        self.hashes[name] = sha(b)
        return b

    def json(self, name):
        return json.loads(self.read(name), object_pairs_hook=unique)

    def rows(self, name):
        r = csv.DictReader(io.StringIO(self.read(name).decode("utf-8")), strict=True)
        require(r.fieldnames and len(r.fieldnames) == len(set(r.fieldnames)), "invalid CSV header")
        rows = list(r)
        require(rows and all(None not in x and None not in x.values() for x in rows), "invalid CSV rows")
        return rows


def periodic(archive, manifest="periodic-manifest.json", prefix="periodic-output/", expected=True):
    cfg = archive.json(manifest)
    meta = archive.json(prefix+"periodic.json")
    done = archive.json(prefix+"complete.json")
    settings = cfg["settings"]; spec = settings["periodic"]
    T, N, beats = 60./settings["hr"], spec["phases"], meta["cycles"]
    require(done == {"status":"completed","mode":"periodic","converged":expected}
            and meta["converged"] is expected and meta["period_s"] == T and meta["phases"] == N
            and 1 <= beats <= spec["max_cycles"], "periodic completion mismatch")
    domains = cfg["domains"]
    require(all(d["dimension"] in ("0d","1d") for d in domains), "unsupported native domain")
    nwin = math.ceil(T/N/settings["macro_dt_s"])
    groups = groupby(archive.rows(prefix+"periodic_windows.csv"), key=lambda r: tuple(r[k] for k in
        ("beat","phase","nominal_window","t0_s","t1_s","rejected_steps")))
    count = retries = 0; end = 0.; totals = Counter(); hist = defaultdict(Counter)
    beat_counts = Counter(); phase_ends = {}
    for identity, rows in groups:
        b, p, w = map(int, identity[:3]); t0, t1 = map(finite, identity[3:5]); r = int(identity[5])
        require(1<=b<=beats and 1<=p<=N and 1<=w<=nwin and t0==end and t1>t0 and r>=0,
                "invalid accepted-window clock")
        begin = T*((b-1)+(p-1)/N); stop = T*((b-1)+p/N)
        target = begin+(stop-begin)*w/nwin if w<nwin else stop
        require(t0>=begin-32*math.ulp(begin) and (t1<=target or close(t1,target)), "window crosses phase boundary")
        seen=set()
        for row in rows:
            d=int(row["domain"]); sub=int(row["native_substeps"])
            require(0<=d<len(domains) and d not in seen and sub>0 and row["dimension"]==domains[d]["dimension"], "native step evidence incomplete")
            seen.add(d); totals[d]+=sub; hist[d][sub]+=1
        require(seen==set(range(len(domains))), "missing domain step")
        count+=1; retries+=r; end=t1; beat_counts[b]+=1
        if w==nwin and close(end,stop): phase_ends[b,p]=end
    require(count==meta["accepted_steps"] and retries==meta["rejected_steps"] and close(end,beats*T)
            and len(phase_ends)==beats*N, "accepted count or horizon mismatch")
    result={"converged":expected,"cycles":beats,"accepted_windows":count,"retries":retries,
            "substep_totals":dict(totals),"substep_histograms":{k:dict(v) for k,v in hist.items()},
            "strict_single_substep_eligible":all(set(v)=={1} for v in hist.values()) and retries==0,
            "first_beat_rejection_control":not expected}
    if not expected:
        require(beats==1 and meta["stable_cycles"]==0 and meta["previous_available"] is False,
                "single beat incorrectly classified")
        return result
    info=archive.rows(prefix+"periodic_channels.csv"); labels=archive.rows(prefix+"periodic_labels.csv")
    keys=[r["channel"] for r in info]; bykey={r["channel"]:r for r in labels}
    require(len(keys)==len(set(keys)) and set(keys)==set(bykey) and len(labels)==len(keys), "channel mismatch")
    prev=archive.rows(prefix+"periodic_previous.csv"); last=archive.rows(prefix+"periodic_last.csv")
    require(len(prev)==len(last)==N and all(set(r)==set(keys)|{"phase_s"} for r in prev+last), "incomplete sampled beat")
    kinds={r["channel"]:r["kind"] for r in info}; tol={r["channel"]:finite(r["abs_tol"]) for r in info}
    require(all(v>0 for v in tol.values()), "invalid tolerance")
    worst=0.
    for j,(a,b) in enumerate(zip(prev,last),1):
        require(close(finite(a["phase_s"]),j*T/N) and close(finite(b["phase_s"]),j*T/N), "phase grid changed")
        for k in keys:
            x,y=finite(a[k]),finite(b[k]); worst=max(worst,abs(x-y)/(tol[k]+spec["relative"]*max(abs(x),abs(y))))
    require(worst<=1. and close(worst,meta["worst_scaled_error"],1e-12), "consecutive beat not converged")
    stores={}; portcols={}; chamber={}
    for i,d in enumerate(domains):
        storage=[]
        if d["dimension"]=="0d":
            for m in d["config"]["modules"]:
                if m["type"]=="Pressure": require(m["name"] in d["ports"], "open external supply")
                if m["type"] not in ("C","Chamber"): continue
                found=[k for k,l in bykey.items() if l["domain"]==str(i) and l["object"]==m["name"] and kinds[k]=="volume_m3"]
                require(len(found)==1,"unmapped native storage")
                storage.append((found[0],1.))
                if m["type"]=="Chamber": chamber[m["name"]]=found[0]
        else:
            for v in d["config"]["network"]:
                dx=v["L"]/v["M"]
                for j in range(v["M"]):
                    k=f'd{i}_{v["label"]}_a_{j}'; l=bykey[k]
                    require(kinds[k]=="area_m2" and l["domain"]==str(i) and l["object"]==v["label"] and l["cell"]==str(j)
                            and close(finite(l["x_m"]),(j+.5)*dx,dx*1e-12),"actual mesh mismatch")
                    storage.append((k,dx))
        require(storage,"empty native inventory")
        stores[i]=storage; portcols[i]=[f"q_d{i}_p{j}" for j in range(len(d["ports"]))]
        require(all(kinds.get(k)=="interface_inward_flow_m3_s" for k in portcols[i]),"missing native flow")
    def volumes(row):
        out=[]
        for i in stores:
            values=[finite(row[k])*f for k,f in stores[i]]
            require(min(values)>0.,"nonpositive native volume")
            out.append(math.fsum(values))
        return out
    first=volumes(prev[-1]); before=first[:]; max_domain=max_global=max_junction=0.; integrated=Counter()
    for row in last:
        after=volumes(row)
        for i,cols in portcols.items():
            q=math.fsum(finite(row[k]) for k in cols)*T/N
            max_domain=max(max_domain,abs(after[i]-before[i]-q))
            for k in cols: integrated[k]+=finite(row[k])*T/N
        for j in cfg["junctions"]:
            cols=[portcols[p["model"]][p["port"]] for p in j["ports"]]
            max_junction=max(max_junction,abs(math.fsum(finite(row[k]) for k in cols))*T/N)
        max_global=max(max_global,abs(math.fsum(after)-math.fsum(first))); before=after
    require(max_domain<=1e-11 and max_global<=1e-9 and max_junction<=1e-10*T/N,"phase inventory balance failed")
    history=archive.rows(prefix+"periodic_history.csv")
    require(len(history)==beats and all(finite(r["external_inward_m3"])==0. for r in history), "external volume supply")
    stable=0; cumulative=0
    for b,r in enumerate(history,1):
        cumulative+=beat_counts[b]
        require(int(r["cycle"])==b and int(r["accepted_steps"])==cumulative,"history counts mismatch")
        stable=stable+1 if b>1 and finite(r["worst_scaled_error"])<=1 else 0
        require(int(r["stable_cycles"])==stable and abs(finite(r["inventory_change_m3"]))<=1e-9,"history convergence/inventory mismatch")
    require(stable>=spec["consecutive"] and close(finite(history[-1]["worst_scaled_error"]),worst,1e-12),"insufficient periodic stability")
    result.update(worst_scaled_error=worst,max_phase_domain_balance_m3=max_domain,max_phase_global_drift_m3=max_global,
                  max_phase_junction_balance_m3=max_junction,initial_inventory_m3=math.fsum(first),
                  final_inventory_m3=math.fsum(before),port_net_volume_m3=dict(integrated),
                  ventricular_excursion_m3={n:max(finite(r[k]) for r in [prev[-1],*last])-min(finite(r[k]) for r in [prev[-1],*last])
                       for n,k in chamber.items() if n in ("LV","RV")})
    return result


def territory(a):
    rows=a.rows("native_multiterritory_ledger.csv"); cells=a.rows("native_multiterritory_fields.csv")
    T=.8; N=2000; domains={"heart":["h_a","h_v"],"fv":["aorta","a1","a2","v1_in","v1_out","v2_in","v2_out"],
                           "bed1":["b1_a","b1_v"],"bed2":["b2_a","b2_v"]}
    junctions=[("h_a","aorta"),("a1","b1_a"),("a2","b2_a"),("b1_v","v1_in"),("b2_v","v2_in"),("h_v","v1_out","v2_out")]
    cumulative=Counter(); before={d:finite(rows[0][d+"_before"]) for d in domains}; initial=before.copy()
    maxd=maxj=maxg=0.; end=0.; byphase={0:before["fv"]}; steps=Counter()
    for r in rows:
        k=int(r["k"]); t0,t1=finite(r["t0"]),finite(r["t1"])
        require(0<=k<N and t0==end and t1>t0 and (t1<=T*(k+1)/N or close(t1,T*(k+1)/N)),"invalid territory clock")
        steps[k]+=1
        after={d:finite(r[d+"_after"]) for d in domains}
        require(min(after.values())>0 and all(finite(r[d+"_before"])==before[d] for d in domains),"territory history discontinuity")
        for d,ports in domains.items():
            maxd=max(maxd,abs(after[d]-before[d]-math.fsum(finite(r[p]) for p in ports)))
            for p in ports: cumulative[p]+=finite(r[p])
        for ports in junctions: maxj=max(maxj,abs(math.fsum(finite(r[p]) for p in ports)))
        require(all(finite(r[p])==0. for p in ("ext_heart","ext_bed1","ext_bed2")),"unexpected external supply")
        maxg=max(maxg,abs(math.fsum(after.values())-math.fsum(initial.values())))
        if (k+1)%50==0 and close(t1,T*(k+1)/N): byphase[(k+1)//50]=after["fv"]
        before=after;end=t1
    require(len(steps)==N and close(end,T) and len(byphase)==41,"incomplete territory trajectory")
    geom={"aorta":(.06,12),"artery1":(.08,16),"artery2":(.1,20),"vein1":(.08,16),"vein2":(.1,20)}
    data=defaultdict(dict)
    for r in cells:
        key=(int(r["phase"]),r["vessel"]); j=int(r["cell"]); v=finite(r["area_m2"]); finite(r["flow_m3_s"])
        require(key[1] in geom and 0<=key[0]<=40 and 0<=j<geom[key[1]][1] and j not in data[key] and v>0
                and close(finite(r["time_s"]),key[0]*T/40),"invalid territory cell evidence")
        data[key][j]=v
    error=0.
    for p in range(41):
        total=0.
        for name,(length,n) in geom.items():
            v=data[p,name];require(len(v)==n,"incomplete native cells");total+=length/n*math.fsum(v.values())
        error=max(error,abs(total-byphase[p]))
    require(maxd<=1e-12 and maxj<=1e-12 and maxg<=1e-10 and error<=2e-12,"territory conservation failure")
    arterial=[cumulative["b1_a"],cumulative["b2_a"]]; venous=[-cumulative["v1_out"],-cumulative["v2_out"]]
    require(min(arterial+venous)>0.,"nonpositive regional transport")
    return {"accepted_windows":len(rows),"max_domain_balance_m3":maxd,"max_junction_balance_m3":maxj,
            "max_global_drift_m3":maxg,"max_field_inventory_error_m3":error,
            "arterial_inflow_m3":arterial,"venous_return_m3":venous,
            "heart_out_m3":-cumulative["h_a"],"heart_return_m3":cumulative["h_v"],
            "heart_storage_change_m3":before["heart"]-initial["heart"],
            "heart_transport_storage_error_m3":abs(before["heart"]-initial["heart"]-cumulative["h_a"]-cumulative["h_v"]),
            "periodicity_claimed":False}


def refinement(a):
    levels={"t0":(16,128),"t1":(16,256),"t2":(16,512),"t3":(16,1024),"s0":(8,1024),"s2":(32,1024),"s3":(64,1024)}
    T=1./64.; L=.1; groups=defaultdict(list); data=defaultdict(dict); inv={}; maxmass=maxjunction=maxrcr=0.
    for r in a.rows("native_refinement_ledger.csv"): groups[r["case"]].append(r)
    require(set(groups)==set(levels),"wrong refinement series")
    for name,(n,steps) in levels.items():
        rows=groups[name];require(len(rows)==steps,"wrong refinement window count")
        end=0.; inv[name,0]=finite(rows[0]["v1_before"])
        for j,r in enumerate(rows):
            d={k:finite(v) for k,v in r.items() if k!="case"}
            t0,t1=d["t0"],d["t1"]; h=t1-t0
            require(d["k"]==j and d["cells"]==n and t0==end and close(t1,T*(j+1)/steps) and 0<h<.65*d["max_dt1"],"invalid refinement grid")
            maxmass=max(maxmass,abs(d["v1_after"]-d["v1_before"]-d["q1d_0"]-d["q1d_1"]))
            for i in (0,1):
                get=lambda k:d[f"{k}_{i}"]
                maxjunction=max(maxjunction,abs(get("q0d")+get("q1d")))
                C=1/(5.,4.)[i]; R1=(.4,.5)[i]; R2=(.6,.7)[i]; f=(10400.,9600.)[i]/133.322387415
                pc=(C*get("s0")+h*(get("p1")/133.322387415/R1+f/R2))/(C+h*(1/R1+1/R2))
                maxrcr=max(maxrcr,abs(pc-get("s1")))
            end=t1
            if (j+1)%(steps//16)==0: inv[name,(j+1)//(steps//16)]=d["v1_after"]
    for r in a.rows("native_refinement_fields.csv"):
        name=r["case"]; p=int(r["phase"]); j=int(r["cell"]); n=levels[name][0]; x=finite(r["area_m2"]); q=finite(r["flow_m3_s"])
        require(0<=p<=16 and 0<=j<n and j not in data[name,p] and x>0. and close(finite(r["time_s"]),T*p/16),"invalid refinement cells")
        data[name,p][j]=(x,q)
    profiles={}; inventory_error=0.
    for name,(n,_) in levels.items():
        vector=[]; group=n//8
        for p in range(17):
            v=data[name,p];require(len(v)==n,"missing refinement cell")
            inventory_error=max(inventory_error,abs(L/n*math.fsum(x[0] for x in v.values())-inv[name,p]))
            for b in range(8):
                chunk=[v[j] for j in range(b*group,(b+1)*group)]
                vector.append((math.fsum(x[0] for x in chunk)/group/(math.pi*.003**2),math.fsum(x[1] for x in chunk)/group/1e-5))
        profiles[name]=vector
    require(maxmass<=2e-15 and maxjunction<=1e-15 and maxrcr<=1e-6 and inventory_error<=2e-12,"refinement ledger failure")
    def error(a,b):
        v=profiles[a]; w=profiles[b]
        return math.sqrt(math.fsum((x[0]-y[0])**2+(x[1]-y[1])**2 for x,y in zip(v,w))/len(v))
    results={}
    for name,ids in (("space",("s0","t3","s2","s3")),("time",("t0","t1","t2","t3"))):
        adj=[error(x,y) for x,y in zip(ids,ids[1:])]; fine=[error(x,ids[-1]) for x in ids[:-1]]
        require(min(adj+fine)>0 and all(x/y>=1.05 for x,y in zip(fine,fine[1:])),"nonconvergent native field sequence")
        results[name]={"adjacent_errors":adj,"apparent_orders":[math.log2(x/y) for x,y in zip(adj,adj[1:])],"to_finest":fine}
    return {"series":results,"max_native_mass_m3":maxmass,"max_junction_m3":maxjunction,
            "max_rcr_pressure_mmhg":maxrcr,"max_field_inventory_error_m3":inventory_error}


def review(kind,path):
    run,id,digest=SOURCES[kind]; a=Archive(path,digest)
    if kind=="periodic":
        result=periodic(a); result["negative_control"]=periodic(a,"one-beat.json","one-beat-output/",False)
    elif kind=="territory": result=territory(a)
    else: result=refinement(a)
    return {"schema":1,"status":"pass","scope":"independent archived synthetic native validation; no solver execution or literature qualification",
            "run_id":run,"artifact_id":id,"source_head_sha":HEAD,"archive_sha256":a.digest,"input_sha256":a.hashes,"results":result}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("kind",choices=SOURCES);p.add_argument("archive",type=pathlib.Path);p.add_argument("receipt",type=pathlib.Path)
    args=p.parse_args();require(not args.receipt.exists() and not args.receipt.is_symlink(),"new receipt required")
    report=review(args.kind,args.archive)
    with args.receipt.open("x",encoding="utf-8") as f: json.dump(report,f,sort_keys=True,indent=2,allow_nan=False);f.write("\n")
    print(json.dumps(report["results"],sort_keys=True,indent=2,allow_nan=False))
