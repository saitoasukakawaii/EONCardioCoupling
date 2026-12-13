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
    return {k: {"dimension": d, "ports": p, "defaults": v} for k, (d,p,v) in CATALOG.items()}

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

def compile_graph(doc):
    require(isinstance(doc,dict) and doc.get("version")==2 and type(doc.get("version")) is int, "expected .eon version 2")
    require(set(doc)<= {"version","nodes","edges","settings"}, "unknown graph field")
    nodes, edges, settings = doc.get("nodes"),doc.get("edges"),doc.get("settings",{})
    require(isinstance(nodes,list) and 1<=len(nodes)<=MAX_NODES and isinstance(edges,list) and len(edges)<=1024, "graph size")
    require(isinstance(settings,dict) and set(settings)<= {"hr","duration_s","macro_dt_s","max_0d_dt_s","rho","mu","cfl","initial_pressure_pa","integrator","field_stride"}, "unknown settings")
    settings = {"hr":75.,"duration_s":.02,"macro_dt_s":.0004,"max_0d_dt_s":.0002,"rho":1060.,"mu":.004,"cfl":.5,"initial_pressure_pa":10000.,"integrator":"backward_euler","field_stride":10,**settings}
    for k,v in settings.items():
        if k=="integrator": require(v in ("backward_euler","rk4"),"unsupported integrator")
        elif k=="field_stride": require(type(v) is int and 1<=v<=100000,"invalid field_stride")
        else: number(v,k,k!="initial_pressure_pa")
    require(settings["cfl"]<=1 and settings["duration_s"]/settings["macro_dt_s"]<=100000, "step/CFL budget")
    nd, endpoints, total_cells = {},[],0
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
    mixed=set(); internal1=set(); pinit={}; stor={}
    for j, ps in groups.items():
        a=[p for p in ps if nd[p[0]][1]=="0d"]
        b=[p for p in ps if nd[p[0]][1]=="1d"]
        s=[p for p in a if p[1]=="p"]
        js=[p for p in ps if nd[p[0]][0]=="Junction"]
        require(len(s)<=1 and len(js)<=1 and len(a)+len(b)>=2,"ambiguous or dangling hydraulic node")
        if s: stor[j]=s[0][0]
        pinit[j]=nd[js[0][0]][3]["P_pa"] if js else settings["initial_pressure_pa"]
        if a and b:
            require(not s,"dynamic or prescribed pressure storage directly on 1D interface unsupported; connect an explicit physical branch")
            mixed.add(j)
        elif b:
            ins=sum(p[1]=="in" for p in b); outs=len(b)-ins
            require((outs==1 and 1<=ins<=3) or (outs==2 and ins==1),"unsupported native 1D junction degree")
            internal1.add(j)
        elif not s:
            require(settings["integrator"]=="backward_euler","massless internal 0D junction requires BE")
    require(mixed,"mixed workspace requires at least one 0D/1D interface; use original GUI for pure 0D")
    # Merge same-dimension domains only where the native solver owns the junction.
    physical=[i for i,n in nd.items() if n[1]!="topology"]
    domains=Union(physical)
    for j,ps in groups.items():
        for d in ("0d","1d"):
            if d=="1d" and j not in internal1: continue
            ids=[i for i,p in ps if nd[i][1]==d]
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
                 "solver":{"Period":60/settings["hr"],"Ccfl":settings["cfl"]},"network":network}
            compiled.append({"dimension":d,"config":cfg,"ports":ports})
    require(total_cells * math.ceil(settings["duration_s"]/settings["macro_dt_s"]/settings["field_stride"])<=2000000,"field output budget")
    return {"version":1,"settings":settings,"domains":compiled,
            "junctions":[{"name":jnames[j],"initial_pressure_pa":pinit[j],"ports":jp[j]} for j in sorted(mixed)]}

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
