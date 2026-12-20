#!/usr/bin/env python3
"""Compile a versioned hydraulic graph into native 0D/1D domains (no numerical mocks)."""
import argparse
import json
import math
import re
from pathlib import Path
import sys

PA_PER_MMHG = 133.322387415
MAX_NODES = 256
MAX_CELLS = 20000
# All 1D parameters are SI; 0D parameters retain upstream mmHg/mL/s.
CATALOG = {
    "Junction": ("topology", ["p"], {"P_pa": 10000.0}),
    "Pressure": ("0d", ["p"], {"P": 75.0}),
    "C": ("0d", ["p"], {"C": 1.0, "Vinit": 80.0, "V0": 0.0}),
    "Chamber": ("0d", ["p"], {"Ep": .07, "Ea": 2.43, "Vinit": 120.0, "V0": 5.0, "activation": "liang_ventricle"}),
    "R": ("0d", ["in", "out"], {"R": 1.0}),
    "RL": ("0d", ["in", "out"], {"R": .1, "L": .001}),
    "Valve": ("0d", ["in", "out"], {"R": .03}),
    "RCR": ("0d", ["in", "out"], {"Rp": .08, "Rd": .8, "C": 1.0, "Vinit": 80.0}),
    "Vessel1D": ("1d", ["in", "out"], {"L": .1, "M": 20, "R0": .003, "E": 700000., "h0": .0003, "Pd": 10000.}),
    "TaperedVessel1D": ("1d", ["in", "out"], {"L": .1, "M": 20, "Rp": .003, "Rd": .0028, "E": 700000., "h0": .0003, "Pd": 10000.}),
    "Vein1D": ("1d", ["in", "out"], {"L": .1, "M": 20, "R0": .005, "E": 70000., "h0": .0005, "Pinit": 1000.}),
}
def catalog():
    return {**{k: {"dimension": d, "ports": p, "defaults": v} for k, (d,p,v) in CATALOG.items()},
            "Network1D":{"dimension":"1d","ports":[],"defaults":{},"importOnly":True}}

def require(ok, msg):
    if not ok:
        raise ValueError(msg)

def number(v, name, positive=False):
    require(type(v) in (float,int) and math.isfinite(v) and (not positive or v > 0), "invalid "+name)
    return v

class Union:
    def __init__(self, items):
        self.p = {i:i for i in items}
    def find(self, a):
        while self.p[a] != a:
            self.p[a] = self.p[self.p[a]]
            a = self.p[a]
        return a
    def join(self, a,b):
        a,b = self.find(a),self.find(b)
        if a!=b: self.p[max(a,b)] = min(a,b)

def expand_networks(doc, settings=None):
    """Expand an explicitly encapsulated native tree into ordinary vessel
    modules before domain partition. No unsupported native field is dropped."""
    if not isinstance(doc,dict) or not isinstance(doc.get("nodes"),list):
        return doc
    if not any(isinstance(n,dict) and n.get("type")=="Network1D" for n in doc["nodes"]):
        return doc
    require(len(doc["nodes"])<=MAX_NODES,"too many graph nodes")
    result={**doc,"nodes":[],"edges":[]};aliases={};internal=[]
    if settings is None:
        settings=validate_settings(doc.get("settings",{}))
    period=60/settings["hr"]
    outer_ids=set()
    for n in doc["nodes"]:
        require(isinstance(n,dict),"invalid network module")
        name=n.get("id")
        require(isinstance(name,str) and re.fullmatch("[A-Za-z][A-Za-z0-9_]{0,63}",name) and not name.startswith("EON_") and name not in outer_ids,"invalid/duplicate outer module id")
        outer_ids.add(name)
        if n.get("type")!="Network1D":
            result["nodes"].append(n);continue
        require(set(n)<= {"id","type","params","x","y"},"unknown Network1D field")
        p=n.get("params")
        require(isinstance(p,dict) and set(p)=={"config"} and isinstance(p["config"],dict),"Network1D requires native config")
        c=p["config"]
        require(set(c)<= {"project_name","blood","solver","network"},"unsupported native network configuration field")
        blood=c.get("blood",{});solver=c.get("solver",{})
        require(isinstance(blood,dict) and set(blood)<= {"rho","mu","sigma"} and isinstance(solver,dict) and set(solver)<= {"Period","Ccfl","couplingConservativeJunctions"},"unsupported native solver or blood field")
        require(solver.get("couplingConservativeJunctions") is True,
                "Network1D requires explicit solver.couplingConservativeJunctions=true; review and migrate legacy junction settings before import")
        for key in ("rho","mu"):
            require(math.isclose(number(blood.get(key,settings[key]),key,True),settings[key],rel_tol=1e-12),"imported "+key+" differs from graph settings")
        require(number(blood.get("sigma",.5),"sigma")==.5,"import supports sigma=.5")
        require(math.isclose(number(solver.get("Period",period),"Period",True),period,rel_tol=1e-12),"imported Period differs from graph")
        require(math.isclose(number(solver.get("Ccfl",settings["cfl"]),"Ccfl",True),settings["cfl"],rel_tol=1e-12),"imported CFL differs from graph")
        vessels=c.get("network")
        require(isinstance(vessels,list) and 1<=len(vessels)<=MAX_NODES,"invalid imported vessel list")
        endpoints={};labels=set();native=[]
        for v in vessels:
            require(isinstance(v,dict),"invalid native vessel")
            label=v.get("label")
            require(isinstance(label,str) and re.fullmatch("[A-Za-z][A-Za-z0-9_]{0,63}",label) and label not in labels,"invalid/duplicate native label")
            labels.add(label);ident=name+"__"+label
            require(len(ident)<=64,"expanded vessel ID too long")
            sn,tn=v.get("sn"),v.get("tn")
            require(type(sn) is int and type(tn) is int and 1<=sn<=2*len(vessels) and 1<=tn<=2*len(vessels) and sn!=tn,"invalid native node IDs")
            if v.get("vesselType")=="vein":
                kind="Vein1D";require(v.get("Pd",0)==0,"vein Pd must be zero")
            elif "Rp" in v or "Rd" in v:
                kind="TaperedVessel1D";require(v.get("wellBalancedArtery") is True,"imported taper requires explicit balanced reconstruction")
            else:
                kind="Vessel1D";require(not v.get("wellBalancedArtery",False),"unsupported reconstruction setting")
            defaults=CATALOG[kind][2]
            metadata={"label","sn","tn","inlet","outletType"}
            if kind=="Vein1D":metadata.update(("vesselType","Pd"))
            elif kind=="TaperedVessel1D":metadata.add("wellBalancedArtery")
            require(set(v)<=set(defaults)|metadata,"unsupported native field for "+label)
            require(set(defaults)<=set(v),"missing explicit native vessel parameter for "+label)
            params={k:v[k] for k in defaults}
            result["nodes"].append({"id":ident,"type":kind,"params":params})
            native.append((v,sn,tn,ident))
            for j,port in ((sn,"in"),(tn,"out")):endpoints.setdefault(j,[]).append((ident,port))
        require(set(endpoints)==set(range(1,max(endpoints)+1)),"native node IDs must be contiguous")
        terminal_ids=set()
        for j,ps in sorted(endpoints.items()):
            ins=sum(p=="in" for _,p in ps);outs=len(ps)-ins
            if len(ps)==1:
                terminal_ids.add(j);aliases[name,"n"+str(j)]=ps[0]
            else:
                require((outs==1 and 1<=ins<=3) or (outs==2 and ins==1),"unsupported native branch topology")
                for other in ps[1:]:
                    internal.append({"a":{"node":ps[0][0],"port":ps[0][1]},"b":{"node":other[0],"port":other[1]}})
        require(terminal_ids,"imported tree has no external ports")
        for v,sn,tn,ident in native:
            for key,j in (("inlet",sn),("outletType",tn)):
                if j in terminal_ids:require(v.get(key)=="external","native terminal must be explicitly external")
                else:require(key not in v,"unexpected native internal boundary")
    require(len(result["nodes"])<=MAX_NODES,"expanded network exceeds module budget")
    require(isinstance(doc.get("edges"),list),"invalid graph edges")
    for e in doc["edges"]:
        require(isinstance(e,dict) and set(e)=={"a","b"},"invalid edge")
        new={}
        for key in ("a","b"):
            x=e[key];require(isinstance(x,dict) and set(x)=={"node","port"},"invalid edge endpoint")
            node,port=x["node"],x["port"]
            require(isinstance(node,str) and isinstance(port,str) and node in outer_ids,"unknown outer endpoint")
            mapped=aliases.get((node,port),(node,port))
            new[key]={"node":mapped[0],"port":mapped[1]}
        result["edges"].append(new)
    result["edges"]+=internal
    return result

def validate_coupling(raw):
    bounds={"abs_flow_tol_m3_s":(1e-16,1e-6),"rel_flow_tol":(0.,1e-2),"gmres_relative_tol":(1e-14,1e-2)}
    counts={"max_iterations":(1,100),"max_backtracks":(1,32),"gmres_restart":(1,128),"gmres_max_iterations":(1,2000)}
    require(isinstance(raw,dict) and set(raw)<=set(bounds)|set(counts)|{"linear_solver"},"unknown coupling settings")
    if "linear_solver" in raw:require(raw["linear_solver"] in ("dense","sparse_gmres"),"unsupported coupling linear_solver")
    for k,(lo,hi) in bounds.items():
        if k in raw:require(lo<=number(raw[k],k)<=hi,"invalid coupling "+k)
    for k,(lo,hi) in counts.items():
        if k in raw:require(type(raw[k]) is int and lo<=raw[k]<=hi,"invalid coupling "+k)
    return dict(raw)

def validate_settings(settings):
    """Check global inputs before a native tree reads them as import defaults."""
    defaults={"hr":75.,"duration_s":.02,"macro_dt_s":.0004,"max_0d_dt_s":.0002,
              "rho":1060.,"mu":.004,"cfl":.5,"initial_pressure_pa":10000.,
              "integrator":"backward_euler","field_stride":10}
    require(isinstance(settings,dict) and set(settings)<=set(defaults)|{"periodic","coupling"}, "unknown settings")
    settings={**defaults,**settings}
    for k,v in settings.items():
        if k in ("periodic","coupling"): continue
        if k=="integrator": require(v in ("backward_euler","rk4"),"unsupported integrator")
        elif k=="field_stride": require(type(v) is int and 1<=v<=100000,"invalid field_stride")
        else: number(v,k,k!="initial_pressure_pa")
    if "coupling" in settings:settings["coupling"]=validate_coupling(settings["coupling"])
    number(60/settings["hr"],"period",True)
    require(settings["cfl"]<=1 and 0<settings["duration_s"]/settings["macro_dt_s"]<=100000, "step/CFL budget")
    return settings

def initial_chamber_elastance(params,hr):
    """Both native 0D chambers and direct pressure ports use Liang timing."""
    T=60/hr
    tv=.714*(-.33*T*T+.69*T+.029); ta=.6*tv
    require(tv>0 and tv<T and 2*ta<T and ta+.05<T,"invalid Liang activation timing")
    if params["activation"]=="liang_atrium":
        age=ta+.05
        activation=.5*(1-math.cos(math.pi*age/ta)) if age<2*ta else 0.
    else:
        tau=(30.2*math.exp(-hr/81.2)+31.4)*.001
        activation=math.exp(-(T-tv)/tau)
    return number(params["Ep"]+params["Ea"]*activation,"initial chamber elastance",True)

def compile_graph(doc):
    require(isinstance(doc,dict) and doc.get("version")==2 and type(doc.get("version")) is int, "expected .eon version 2")
    require(set(doc)<= {"version","nodes","edges","settings"}, "unknown graph field")
    settings=validate_settings(doc.get("settings",{}))
    doc=expand_networks(doc,settings)
    nodes,edges=doc.get("nodes"),doc.get("edges")
    require(isinstance(nodes,list) and 1<=len(nodes)<=MAX_NODES and isinstance(edges,list) and len(edges)<=1024, "graph size")
    nd, endpoints, total_cells = {},[],0
    chamber_elastance={}
    for n in nodes:
        require(isinstance(n,dict) and set(n)<= {"id","type","params","x","y"}, "unknown module field")
        i,t=n.get("id"),n.get("type")
        require(isinstance(i,str) and re.fullmatch("[A-Za-z][A-Za-z0-9_]{0,63}",i) and not i.startswith("EON_") and i not in nd,"invalid/duplicate id")
        require(isinstance(t,str) and t in CATALOG,"unsupported module "+str(t))
        d,ports,defaults=CATALOG[t]
        raw=n.get("params",{})
        require(isinstance(raw,dict) and set(raw)<=set(defaults),"unknown parameters for "+i)
        p={**defaults,**raw}
        for k,v in p.items():
            if k=="activation":
                require(v in ("liang_ventricle","liang_atrium"),"unsupported chamber activation")
            else:
                number(v,i+"."+k,k not in ("P","P_pa","Pd","V0"))
                if k=="M": require(type(v) is int and 2<=v<=4000,"invalid cell count")
        if t=="Chamber": chamber_elastance[i]=initial_chamber_elastance(p,settings["hr"])
        if d=="1d": total_cells+=p["M"]
        for k in ("x","y"):
            if k in n: number(n[k],k)
        nd[i]=(t,d,ports,p)
        endpoints.extend((i,a) for a in ports)
    require(total_cells<=MAX_CELLS,"cell budget")
    nets=Union(endpoints); used=set(); seen=set()
    for e in edges:
        require(isinstance(e,dict) and set(e)=={"a","b"},"invalid edge")
        pair=[]
        for v in (e["a"],e["b"]):
            require(isinstance(v,dict) and set(v)=={"node","port"} and isinstance(v["node"],str) and isinstance(v["port"],str),"invalid endpoint")
            q=(v["node"],v["port"])
            require(q in nets.p,"unknown endpoint")
            pair.append(q)
        a,b=pair
        require(a!=b and a[0]!=b[0] and tuple(sorted(pair)) not in seen,"self/duplicate edge")
        seen.add(tuple(sorted(pair))); used.update(pair); nets.join(a,b)
    require(set(endpoints)==used,"unconnected port")
    groups={}
    for p in endpoints: groups.setdefault(nets.find(p),[]).append(p)
    jnames={j:"EON_J"+str(k+1) for k,j in enumerate(sorted(groups))}
    # Classify physical nodes and explicit pressure initializers.
    mixed=set(); internal1=set(); pinit={}; stor={}; direct={}; explicit_initial=set()
    for j, ps in groups.items():
        a=[p for p in ps if nd[p[0]][1]=="0d"]
        b=[p for p in ps if nd[p[0]][1]=="1d"]
        s=[p for p in a if p[1]=="p"]
        js=[p for p in ps if nd[p[0]][0]=="Junction"]
        require(len(s)<=1 and len(js)<=1 and len(a)+len(b)>=2,"ambiguous or dangling hydraulic node")
        if s: stor[j]=s[0][0]
        pinit[j]=nd[js[0][0]][3]["P_pa"] if js else settings["initial_pressure_pa"]
        if js:explicit_initial.add(j)
        if a and b:
            if s:
                require(nd[s[0][0]][0] in ("C","Chamber"),"prescribed pressure directly on 1D interface unsupported; connect a physical branch")
                direct[j]=s[0][0]
                kind,_,_,params=nd[direct[j]]
                ep=1/params["C"] if kind=="C" else chamber_elastance[direct[j]]
                physical_pressure=PA_PER_MMHG*ep*(params["Vinit"]-params["V0"])
                require(math.isfinite(physical_pressure),"invalid initial storage pressure")
                if j in explicit_initial:
                    require(abs(pinit[j]-physical_pressure)<1e-6,"explicit initial pressure inconsistent with storage")
                pinit[j]=physical_pressure
            mixed.add(j)
        elif b:
            ins=sum(p[1]=="in" for p in b); outs=len(b)-ins
            require((outs==1 and 1<=ins<=3) or (outs==2 and ins==1),"unsupported native 1D junction degree")
            internal1.add(j)
        elif not s:
            require(settings["integrator"]=="backward_euler","massless internal 0D junction requires BE")
    require(mixed,"mixed workspace requires at least one 0D/1D interface; use original GUI for pure 0D")
    # Merge same-dimension domains only where the native solver owns the junction.
    physical=[i for i,n in nd.items() if n[1]!="topology" and i not in direct.values()]
    domains=Union(physical)
    for j,ps in groups.items():
        for d in ("0d","1d"):
            if d=="1d" and j not in internal1: continue
            ids=[i for i,p in ps if nd[i][1]==d and i in domains.p]
            for i in ids[1:]: domains.join(ids[0],i)
    chunks={}
    for i in physical:
        d=nd[i][1];chunks.setdefault((d,domains.find(i)),[]).append(i)
    compiled=[]; jp={j:[] for j in mixed}
    for (d,_), ids in sorted(chunks.items()):
        k=len(compiled); labels=set(ids); relevant={nets.find((i,p)) for i in ids for p in nd[i][2]}
        if d=="0d":
            cfg={"hr":settings["hr"],"integrator":settings["integrator"],"modules":[]}
            ports=[]; names={}
            for j in sorted(relevant):
                if j in mixed:
                    name=jnames[j]; cfg["modules"].append({"type":"Pressure","name":name,"P":pinit[j]/PA_PER_MMHG})
                    jp[j].append({"model":k,"port":len(ports)});ports.append(name)
                elif j in stor:
                    name=stor[j];t,_,_,p=nd[name]
                    cfg["modules"].append({"type":t,"name":name,**p})
                else:
                    name=jnames[j];cfg["modules"].append({"type":"Junction","name":name})
                names[j]=name
            require(ports,"uncoupled 0D island")
            for i in sorted(ids):
                t,_,ps,p=nd[i]
                if len(ps)==2:
                    a,b=[names[nets.find((i,x))] for x in ps]
                    require(a!=b,"shorted branch "+i)
                    cfg["modules"].append({"type":t,"name":i,"from":a,"to":b,**p})
            compiled.append({"dimension":d,"config":cfg,"ports":ports})
        else:
            # External terminals get independent native node IDs even if they
            # meet the same external coupling junction. Internal nodes share IDs.
            keymap={}; terminals=[]; network=[]
            def native_id(i,p):
                j=nets.find((i,p))
                key=j if j in internal1 else (i,p,"external")
                if key not in keymap:
                    keymap[key]=len(keymap)+1
                    if j in mixed: terminals.append((keymap[key],j))
                return keymap[key],j
            for i in sorted(ids):
                t,_,_,p=nd[i]
                sn,a=native_id(i,"in");tn,b=native_id(i,"out")
                require(sn!=tn,"shorted vessel "+i)
                v={"label":i,"sn":sn,"tn":tn,**p}
                if t=="TaperedVessel1D": v["wellBalancedArtery"]=True
                if t=="Vein1D": v.update(vesselType="vein",Pd=0.)
                if a in mixed:v["inlet"]="external"
                if b in mixed:v["outletType"]="external"
                network.append(v)
            require(terminals,"uncoupled 1D island")
            ports=[]
            for native,j in sorted(terminals):
                jp[j].append({"model":k,"port":len(ports)});ports.append(native)
            cfg={"blood":{"rho":settings["rho"],"mu":settings["mu"],"sigma":.5},
                 "solver":{"Period":60/settings["hr"],"Ccfl":settings["cfl"],
                           "couplingConservativeJunctions":True},"network":network}
            compiled.append({"dimension":d,"config":cfg,"ports":ports})
    if "periodic" in settings:
        raw=settings["periodic"]
        defaults={"phases":40,"max_cycles":60,"consecutive":2,
                  "relative":1e-3,"pressure_abs_pa":1.,"flow_abs_m3_s":1e-9,
                  "volume_abs_m3":5e-9,"area_abs_m2":1e-9}
        require(isinstance(raw,dict) and set(raw)<=set(defaults),"unknown periodic setting")
        p={**defaults,**raw}
        for k in ("phases","max_cycles","consecutive"):
            require(type(p[k]) is int and p[k]>0,"invalid periodic "+k)
        require(2<=p["phases"]<=512 and p["max_cycles"]<=200 and p["consecutive"]<=20,"periodic control budget")
        for k in ("pressure_abs_pa","flow_abs_m3_s","volume_abs_m3","area_abs_m2"):number(p[k],k,True)
        number(p["relative"],"periodic.relative")
        require(0<=p["relative"]<=.1,"invalid periodic relative tolerance")
        # run_periodic also limits each phase independently of the total.
        phase_steps=(60/settings["hr"])/p["phases"]/settings["macro_dt_s"]
        require(0<phase_steps<=10000,"periodic phase step budget")
        windows=math.ceil(phase_steps)
        require(windows*p["phases"]*p["max_cycles"]<=200000,"periodic step budget")
        require((4*total_cells+10*len(nodes)+len(endpoints))*p["phases"]<=2000000,"periodic sample budget")
        settings["periodic"]=p
    else:
        # The native runner samples t=0, every full stride and the final window.
        windows=math.ceil(settings["duration_s"]/settings["macro_dt_s"])
        stride=settings["field_stride"]
        samples=1+(windows+stride-1)//stride
        require(total_cells*samples<=2000000,"field output budget")
    storage_index={}
    for j,i in sorted(direct.items()):
        k=len(compiled);storage_index[j]=k;t,_,_,p=nd[i]
        cfg={"name":i,"type":t,**p,"hr":settings["hr"]}
        compiled.append({"dimension":"storage","config":cfg,"ports":[0]})
        jp[j].append({"model":k,"port":0})
    junctions=[]
    for j in sorted(mixed):
        q={"name":jnames[j],"initial_pressure_pa":pinit[j],"ports":jp[j]}
        if j in direct:
            q["storage_initial"]=storage_index[j]
            if j not in explicit_initial:q["initial_pressure_pa"]=None
        junctions.append(q)
    return {"version":1,"settings":settings,"domains":compiled,"junctions":junctions}

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("graph",nargs="?",type=Path)
    ap.add_argument("--out",type=Path)
    ap.add_argument("--catalog",action="store_true")
    a=ap.parse_args()
    def unique(pairs):
        d={}
        for k,v in pairs:
            require(k not in d,"duplicate JSON key");d[k]=v
        return d
    try:
        if a.catalog: result=catalog()
        else:
            require(a.graph is not None,"graph required")
            require(a.graph.stat().st_size<=1048576,"graph file too large")
            result=compile_graph(json.loads(a.graph.read_text(encoding="utf-8"),object_pairs_hook=unique))
        content=json.dumps(result,indent=2,allow_nan=False)+"\n"
        if a.out:a.out.write_text(content,encoding="utf-8")
        else:sys.stdout.write(content)
    except (ValueError,TypeError,KeyError,OSError,OverflowError) as e:
        print(str(e),file=sys.stderr);return 1
    return 0
if __name__=="__main__":sys.exit(main())
