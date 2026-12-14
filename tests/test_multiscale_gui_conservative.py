"""Short real-runner regression for the compiled internal 1D junction policy.

The native kernel is unchanged. Reconstruct the 1D volume balance from sampled
cell areas and signed raw port exchanges. Report the legacy omitted-switch
comparison without assuming that it must fail. Corrupted evidence must fail.
"""
import argparse
import copy
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"tools"))
from multiscale_graph import compile_graph

WINDOW_TOLERANCE_M3=1e-18
CUMULATIVE_TOLERANCE_M3=1e-17


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def one_dimensional_budget(manifest,out,*,conservative=True):
    domains=[(i,d) for i,d in enumerate(manifest["domains"]) if d["dimension"]=="1d"]
    assert len(domains)==1
    index,domain=domains[0]
    if conservative:
        assert domain["config"]["solver"].get("couplingConservativeJunctions") is True, \
            "conservative evidence requires explicit solver.couplingConservativeJunctions=true"
    else:
        assert "couplingConservativeJunctions" not in domain["config"]["solver"]
    network={v["label"]:v for v in domain["config"]["network"]}
    assert len(network)==3 and len(domain["ports"])==3
    volumes={};fields={}
    maximum_flow=0.
    for row in read_rows(out/"fields.csv"):
        assert int(row["domain"])==index
        t=float(row["time_s"]);label=row["vessel"];cell=int(row["cell"])
        x,a,q,p=(float(row[k]) for k in ("x_m","area_m2","flow_m3_s","pressure_pa"))
        assert all(math.isfinite(v) for v in (t,x,a,q,p)) and a>0
        vessel=network[label];dx=vessel["L"]/vessel["M"]
        assert 0<=cell<vessel["M"] and abs(x-(cell+.5)*dx)<1e-15
        key=label,cell
        frame=fields.setdefault(t,{})
        assert key not in frame
        frame[key]=a*dx
        maximum_flow=max(maximum_flow,abs(q))
    expected={(label,cell) for label,v in network.items() for cell in range(v["M"])}
    for t,frame in fields.items():
        assert set(frame)==expected
        volumes[t]=math.fsum(frame.values())
    assert maximum_flow>1e-10 and min(volumes)==0.
    raw={}
    for row in read_rows(out/"exchanges.csv"):
        if int(row["domain"])!=index:
            continue
        t0,t1,q=(float(row[k]) for k in ("t0_s","t1_s","inward_volume_m3"))
        assert all(math.isfinite(v) for v in (t0,t1,q)) and t1>t0
        key=t0,t1
        ports=raw.setdefault(key,{})
        port=int(row["port"])
        assert port not in ports
        ports[port]=q
    previous=0.;residuals=[];accepted=set()
    for row in read_rows(out/"ledger.csv"):
        if int(row["domain"])!=index:
            continue
        t0,t1,dv,reported_q,other,reported_residual=(float(row[k]) for k in
            ("t0_s","t1_s","delta_storage_m3","port_inward_m3","other_inward_m3","residual_m3"))
        assert all(math.isfinite(v) for v in (t0,t1,dv,reported_q,other,reported_residual))
        key=t0,t1
        assert t0==previous and key not in accepted and t1>t0
        assert set(raw[key])==set(range(3)) and other==0.
        q=math.fsum(raw[key].values())
        reconstructed_dv=volumes[t1]-volumes[t0]
        assert abs(reported_q-q)<1e-20,"raw signed port sum differs from ledger"
        assert abs(dv-reconstructed_dv)<1e-20,"native inventory differs from sampled cell areas"
        residual=reconstructed_dv-q
        assert abs(reported_residual-residual)<1e-20
        residuals.append(residual);accepted.add(key);previous=t1
    assert accepted==set(raw) and 1<=len(accepted)<=1000
    assert abs(previous-manifest["settings"]["duration_s"])<1e-14
    assert set(volumes)=={0.}|{t1 for _,t1 in accepted}
    assert json.loads((out/"complete.json").read_text())["status"]=="completed"
    return {"accepted_windows":len(accepted),"duration_s":previous,
            "maximum_window_residual_m3":max(map(abs,residuals)),
            "cumulative_residual_m3":math.fsum(residuals),
            "maximum_flow_m3_s":maximum_flow}


def rejected_mutations(manifest,root):
    """Mutation controls change archived evidence only; never rerun a solver."""
    controls={};folder=root/"mutations";folder.mkdir()
    for name in ("area","flow","sign","config_flag"):
        altered=copy.deepcopy(manifest)
        out=root/"conservative"
        if name=="config_flag":
            for d in altered["domains"]:
                if d["dimension"]=="1d":d["config"]["solver"]["couplingConservativeJunctions"]=False
            (folder/"config_flag.json").write_text(json.dumps(altered,indent=2)+"\n")
        else:
            out=folder/name;shutil.copytree(root/"conservative",out)
            file=out/("fields.csv" if name=="area" else "exchanges.csv")
            rows=read_rows(file)
            if name=="area":
                rows[-1]["area_m2"]=str(float(rows[-1]["area_m2"])*1.05)
            else:
                domain=next(i for i,d in enumerate(manifest["domains"]) if d["dimension"]=="1d")
                row=max((r for r in rows if int(r["domain"])==domain),
                        key=lambda r:abs(float(r["inward_volume_m3"])))
                value=float(row["inward_volume_m3"])
                assert value!=0.
                row["inward_volume_m3"]=str(value+1e-9 if name=="flow" else -value)
            with file.open("w",newline="") as stream:
                writer=csv.DictWriter(stream,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
        try:
            one_dimensional_budget(altered,out)
        except AssertionError as error:
            controls[name]={"status":"rejected","reason":str(error)}
        else:
            raise AssertionError("corrupted evidence accepted: "+name)
    return controls


def observed_sources(args,runner):
    sources={"coupling":ROOT,"coupled_cardio0d":args.cardio0d_source.resolve(),
             "coupled_cardio1d":args.cardio1d_source.resolve()}
    pins={k:subprocess.check_output(["git","-C",str(p),"rev-parse","HEAD"],text=True).strip()
          for k,p in sources.items()}
    assert pins["coupled_cardio0d"]=="01d285332ca03dda19558f3aeb7b230e3ce13f57"
    assert pins["coupled_cardio1d"]=="df4f7c765270efc3cefe40e0a614ce08832d5869"
    for key,path in sources.items():
        command=["git","-C",str(path),"diff","--quiet","HEAD","--"]
        if key=="coupling":command += ["src","include","apps","CMakeLists.txt"]
        subprocess.run(command,check=True)
    cache={}
    for line in (runner.parent/"CMakeCache.txt").read_text().splitlines():
        if line and not line.startswith(("#","//")) and "=" in line:
            key,value=line.split("=",1);cache[key.split(":",1)[0]]=value
    assert Path(cache["CMAKE_HOME_DIRECTORY"]).resolve()==ROOT
    assert Path(cache["EON_CARDIO0D_SOURCE_DIR"]).resolve()==sources["coupled_cardio0d"]
    assert Path(cache["EON_CARDIO1D_SOURCE_DIR"]).resolve()==sources["coupled_cardio1d"]
    for key,value in (("HREATS_STRICT_FP","ON"),("HREATS_NATIVE","OFF"),("USE_OpenMP","OFF")):
        assert cache[key]==value,(key,cache[key])
    keys=("CMAKE_BUILD_TYPE","CMAKE_CXX_COMPILER","CMAKE_Fortran_COMPILER",
          "HREATS_STRICT_FP","HREATS_NATIVE","USE_OpenMP","EONCARDIO1D_ALLOW_FETCH_DEPS")
    return pins,{key:cache[key] for key in keys}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--cardio0d-source",type=Path,default=ROOT/"upstream-cardio0d")
    parser.add_argument("--cardio1d-source",type=Path,default=ROOT/"upstream-cardio1d")
    args=parser.parse_args()
    runner=args.runner.resolve();root=args.output.resolve()
    pins,build=observed_sources(args,runner)
    root.mkdir(parents=True,exist_ok=False)
    graph=json.loads((ROOT/"examples/multiscale/bifurcation.eon").read_text())
    graph["settings"].update(duration_s=.004,macro_dt_s=.0004,field_stride=1)
    manifest=compile_graph(graph)
    one=[d for d in manifest["domains"] if d["dimension"]=="1d"]
    assert len(one)==1 and one[0]["config"]["solver"]["couplingConservativeJunctions"] is True
    (root/"graph.json").write_text(json.dumps(graph,indent=2)+"\n")
    results={}
    for label in ("conservative","legacy_default"):
        case=copy.deepcopy(manifest)
        if label=="legacy_default":
            for domain in case["domains"]:
                if domain["dimension"]=="1d":
                    del domain["config"]["solver"]["couplingConservativeJunctions"]
        path=root/(label+".json");path.write_text(json.dumps(case,indent=2)+"\n")
        out=root/label
        run=subprocess.run([str(runner),str(path),str(out)],text=True,capture_output=True,timeout=90)
        (root/(label+".stdout.txt")).write_text(run.stdout)
        (root/(label+".stderr.txt")).write_text(run.stderr)
        assert run.returncode==0,(label,run.returncode,run.stderr[-4000:])
        results[label]=one_dimensional_budget(case,out,conservative=label=="conservative")
        results[label]["manifest_sha256"]=sha(path)
    good=results["conservative"];bad=results["legacy_default"]
    assert good["maximum_window_residual_m3"]<=WINDOW_TOLERANCE_M3,good
    assert abs(good["cumulative_residual_m3"])<=CUMULATIVE_TOLERANCE_M3,good
    for result in results.values():
        result["within_conservative_budget"]=(result["maximum_window_residual_m3"]<=WINDOW_TOLERANCE_M3
            and abs(result["cumulative_residual_m3"])<=CUMULATIVE_TOLERANCE_M3)
    controls=rejected_mutations(manifest,root)
    subprocess.run([sys.executable,str(ROOT/"tests/audit_multiscale_gui.py"),str(root/"conservative")],check=True)
    receipt={"schema":1,"status":"passed","compiler_sha256":sha(ROOT/"tools/multiscale_graph.py"),
             "runner_sha256":sha(runner),"regression_sha256":sha(Path(__file__)),
             "source_revisions":pins,"native_build":build,"rejected_mutations":controls,
             "window_tolerance_m3":WINDOW_TOLERANCE_M3,
             "cumulative_tolerance_m3":CUMULATIVE_TOLERANCE_M3,"cases":results}
    receipt["raw_inventory"]={str(p.relative_to(root)):{"bytes":p.stat().st_size,"sha256":sha(p)}
                              for p in sorted(root.rglob("*")) if p.is_file()}
    (root/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt,indent=2))


if __name__=="__main__":
    main()
