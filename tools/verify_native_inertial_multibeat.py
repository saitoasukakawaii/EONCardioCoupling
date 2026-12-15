#!/usr/bin/env python3
"""Independent R/L/K native cardiac trajectory and BE energy audit."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

from beat_metrics import ventricular_metrics, self_test as pv_self_test, PA_PER_MMHG as PA, M3_PER_ML as ML
from verify_native_biventricular_full_field import HEART, BED, BED_EP, heart_elastance
from verify_native_biventricular_beat import read, snapshot, PREFIXES, LIMITS as BASE

T, START, DX, C = .8, .8, .025, PA*ML
LIMITS = dict(BASE, momentum_mmhg=1e-7, branch_energy_j=5e-10,
              storage_energy_j=5e-10, domain_step_energy_j=2e-9,
              domain_energy_l1_j=2e-7, interface_work_l1_j=2e-8)
TERMS = ("elastic_storage_delta_j", "inertial_storage_delta_j", "activation_j",
         "elastic_be_dissipation_j", "inertial_be_dissipation_j",
         "resistive_dissipation_j", "quadratic_dissipation_j", "port_work_j",
         "residual_j")


def registered_edges(domain, mode):
    result = []
    for j, (i, k, r, diode) in enumerate(HEART if domain == "h" else BED):
        l = .001 if domain == "h" and j < 4 else 0.
        loss = (.0002 if l else .0001) if mode == "quadratic" else 0.
        result.append((i, k, r, l, loss, diode))
    return result


def flow_oracle(dp, qold, dt, R, L, K, diode):
    """Independent projected momentum root; no production BE helper."""
    z = dp+L*qold/dt
    d = R+L/dt
    z = max(0., z) if diode else z
    q = z/d if K == 0. else 2.*z/(d+math.sqrt(d*d+4.*K*abs(z)))
    return q


def branch_energy(dp, qold, q, dt, R, L, K):
    kinetic = .5*C*L*(q*q-qold*qold)
    be = .5*C*L*(q-qold)**2
    resistance = C*dt*R*q*q
    quadratic = C*dt*K*abs(q)**3
    return kinetic, be, resistance, quadratic, kinetic+be+resistance+quadratic-C*dt*dp*q


def audit(data, mode):
    if mode not in ("inertial", "quadratic"):
        raise ValueError("unknown registered mode")
    beats = 1 if mode == "inertial" else 5
    finish, middle = START+T*beats, START+T*(beats-.5)
    maxima = dict.fromkeys(LIMITS, 0.)
    previous, initial = {}, {}
    histories = {p: [] for p in PREFIXES}
    energy = {p: {d: {term: [] for term in TERMS} for d in ("h", "b")} for p in PREFIXES}
    counts = {p: {key: [0]*4 for key in ("open", "closed", "adverse", "opening", "closing")} for p in PREFIXES}
    interface = {p: [[] for _ in range(4)] for p in PREFIXES}
    times = []
    restarts = iterations = 0

    def measure(key, value):
        if not math.isfinite(value):
            raise ValueError("nonfinite reconstructed residual")
        maxima[key] = max(maxima[key], abs(value))

    for k, row in enumerate(read(data)):
        t0, t1 = row["t0"], row["t1"]
        dt = t1-t0
        df, dr = row["maxdt_full"], row["maxdt_reduced"]
        if min(df, dr) <= 0 or k >= 20000:
            raise ValueError("invalid native time-step bound")
        if not k:
            if t0 != START or t1 != START or any(row[n] != 0. for n in ("newton","internal","restart")):
                raise ValueError("invalid initial row")
        else:
            if (t0 != times[-1] or not t0 < t1 <= finish or t0 < middle < t1 or
                    any(t0 < START+T*b < t1 for b in range(1, beats+1))):
                raise ValueError("noncontinuous or missing exact beat boundary")
            if not (0. < dt <= .0008+1e-15 and dt <= .4*min(df,dr)+1e-15):
                raise ValueError("unmatched BE/FV step")
            if not (row["newton"] == int(row["newton"]) and 0 <= row["newton"] <= 24
                    and 0 <= row["internal"] <= 1e-11 and row["restart"] == int(t0 == middle)):
                raise ValueError("invalid Newton or restart receipt")
            restarts += int(row["restart"])
            iterations += int(row["newton"])
        pair = []
        for prefix in PREFIXES:
            x = snapshot(row,prefix)
            pair.append(x)
            old = previous.get(prefix)
            if min(x["a"]) <= 0. or x["native_volume"] <= 0. or min(x["hq"][:4]) < 0.:
                raise ValueError("invalid area, inventory or unilateral flow")
            for domain, ep, e0, ports, junctions, exchange in (
                    ("h",heart_elastance(t1),heart_elastance(t0),(6,7),(0,3),x["q"][:2]),
                    ("b",BED_EP,BED_EP,(0,3),(1,2),x["q"][6:])):
                p,v,q = (x[domain+n] for n in ("p","v","q"))
                out = [0.]*len(ep)
                totals = dict.fromkeys(TERMS,0.)
                for j,(i,b,R,L,K,diode) in enumerate(registered_edges(domain,mode)):
                    flow, dp = q[j], p[i]-p[b]
                    out[i] += flow
                    out[b] -= flow
                    if not k:
                        continue
                    q0 = old[domain+"q"][j]
                    drive = dp+L*q0/dt
                    if diode and (flow < 0. or (drive <= 0. and flow != 0.)):
                        raise ValueError("inertial valve violated projected drive/zero flow")
                    measure("branch_flow_ml_s",flow-flow_oracle(dp,q0,dt,R,L,K,diode))
                    measure("momentum_mmhg",(R+L/dt)*flow+K*flow*abs(flow)-
                            (max(0.,drive) if diode else drive))
                    dki,dbe,r_loss,k_loss,err = branch_energy(dp,q0,flow,dt,R,L,K)
                    measure("branch_energy_j",err)
                    for term,value in zip(("inertial_storage_delta_j","inertial_be_dissipation_j",
                                           "resistive_dissipation_j","quadratic_dissipation_j"),
                                          (dki,dbe,r_loss,k_loss)):
                        totals[term] += value
                    if diode:
                        c = counts[prefix]
                        c["open"][j] += int(flow > 1e-6)
                        c["closed"][j] += int(flow == 0.)
                        c["adverse"][j] += int(dp < -1e-8 and flow > 1e-6)
                        c["opening"][j] += int(q0 == 0. and flow > 1e-6)
                        c["closing"][j] += int(q0 > 1e-6 and flow == 0.)
                        # Negative instantaneous dp*q can be physical inertial
                        # release; only actual dissipation must be nonnegative.
                        measure("negative_valve_dissipation_j",min(0.,r_loss+k_loss+dbe))
                for i,E in enumerate(ep):
                    if E > 0.:
                        if v[i] < 0.:
                            raise ValueError("negative chamber volume")
                        measure("pressure_law_mmhg",p[i]-E*(v[i]-20.))
                        if k:
                            v0 = old[domain+"v"][i]
                            measure("node_mass_m3",ML*(v[i]-v0+dt*out[i]))
                            u,w = v0-20.,v[i]-20.
                            du = .5*C*(E*w*w-e0[i]*u*u)
                            act = .5*C*(E-e0[i])*u*u
                            loss = .5*C*E*(w-u)**2
                            measure("storage_energy_j",du-act+loss-C*p[i]*(v[i]-v0))
                            totals["elastic_storage_delta_j"] += du
                            totals["activation_j"] += act
                            totals["elastic_be_dissipation_j"] += loss
                    elif v[i] != 0.:
                        raise ValueError("pressure port stores volume")
                for i,j,vol in zip(ports,junctions,exchange):
                    measure("port_pressure_mmhg",p[i]-x["p"][j]/PA)
                    if k:
                        measure("port_exchange_m3",vol-dt*ML*out[i])
                        totals["port_work_j"] += x["p"][j]*vol
                if k:
                    measure("domain_mass_m3",ML*(math.fsum(v)-math.fsum(old[domain+"v"]))-math.fsum(exchange))
                    totals["residual_j"] = math.fsum((totals["elastic_storage_delta_j"],
                        totals["inertial_storage_delta_j"],-totals["activation_j"],
                        totals["elastic_be_dissipation_j"],totals["inertial_be_dissipation_j"],
                        totals["resistive_dissipation_j"],totals["quadratic_dissipation_j"],
                        -totals["port_work_j"]))
                    measure("domain_step_energy_j",totals["residual_j"])
                    for name,val in totals.items():
                        energy[prefix][domain][name].append(val)
            fv = DX*math.fsum(x["a"])
            total = ML*(math.fsum(x["hv"])+math.fsum(x["bv"]))+fv
            measure("native_inventory_m3",fv-x["native_volume"])
            measure("external_supply_m3",x["heart_external"])
            measure("external_supply_m3",x["bed_external"])
            if not k:
                if any(x["q"]) or any(x["work"]):
                    raise ValueError("initial nonzero interval exchange")
                initial[prefix] = total
            else:
                measure("fv_inventory_m3",fv-DX*math.fsum(old["a"])-math.fsum(x["q"][2:6]))
                for j,zi in enumerate((0,6,7,1)):
                    measure("junction_m3",x["q"][zi]+x["q"][2+j])
                    measure("native_work_j",x["work"][j]-x["p"][j]*x["q"][2+j])
                    interface[prefix][j].append(x["work"][j]+x["p"][j]*x["q"][zi])
            measure("total_inventory_drift_m3",total-initial[prefix])
            histories[prefix].append(x)
            previous[prefix] = x
        full, ref = pair
        if not k and full != ref:
            raise ValueError("independent trajectories have different initial states")
        for field,key in (("p","trajectory_pressure_pa"),("hp","trajectory_0d_pressure_mmhg"),
                          ("bp","trajectory_0d_pressure_mmhg"),("hv","trajectory_0d_volume_ml"),
                          ("bv","trajectory_0d_volume_ml"),("hq","trajectory_0d_flow_ml_s"),
                          ("bq","trajectory_0d_flow_ml_s"),("q","trajectory_exchange_m3"),
                          ("a","trajectory_area_m2"),("f","trajectory_flow_m3_s")):
            for a,b in zip(full[field],ref[field]):
                measure(key,a-b)
        times.append(t1)
    if (not times or times[-1] != finish or len(times)-1 < 1000*beats or
            restarts != 1 or not iterations):
        raise ValueError("incomplete registered trajectory or restart")
    indices = [times.index(START+T*b) for b in range(beats+1)]
    summaries = {}
    for prefix in PREFIXES:
        c = counts[prefix]
        if not all(a and b for a,b in zip(c["open"],c["closed"])) or not sum(c["adverse"]):
            raise ValueError("inertial cardiac fixture failed to exercise open/closed and adverse-gradient conduction")
        histories_p = histories[prefix]
        metrics = []
        for left,right in zip(indices,indices[1:]):
            samples = histories_p[left:right+1]
            m = {}
            for name,node,inlet,outlet in (("LV",1,0,1),("RV",3,2,3)):
                r = ventricular_metrics(times[left:right+1],[x["hp"][node] for x in samples],
                    [x["hv"][node] for x in samples],[x["hq"][inlet] for x in samples],
                    [x["hq"][outlet] for x in samples])
                if min(r["ejection_ml"],r["filling_ml"]) <= 0.:
                    raise ValueError("nonpositive ventricular transport")
                measure("ventricular_balance_ml",r["volume_balance_error_ml"])
                m[name] = r
            arterial = math.fsum(x["q"][2] for x in samples[1:])
            venous = -math.fsum(x["q"][5] for x in samples[1:])
            if min(arterial,venous) <= 0.:
                raise ValueError("nonpositive net systemic beat transport")
            m.update(arterial_m3=arterial,venous_m3=venous,end_s=times[right])
            metrics.append(m)
        totals = {domain:{term:math.fsum(values) for term,values in terms.items()}
                  for domain,terms in energy[prefix].items()}
        for domain,terms in energy[prefix].items():
            measure("domain_energy_l1_j",math.fsum(map(abs,terms["residual_j"])))
            # Independent endpoint inertial storage, not merely summed increments.
            direct = .5*C*math.fsum(L*(histories_p[-1][domain+"q"][j]**2-
                histories_p[0][domain+"q"][j]**2)
                for j,(_,_,_,L,_,_) in enumerate(registered_edges(domain,mode)))
            measure("domain_energy_l1_j",totals[domain]["inertial_storage_delta_j"]-direct)
        for values in interface[prefix]:
            measure("interface_work_l1_j",math.fsum(map(abs,values)))
        summaries[prefix[:-1]] = {"valve_counts":c,"beats":metrics,"energy":totals}
    for a,b in zip(summaries["full"]["beats"],summaries["reduced"]["beats"]):
        for name in ("LV","RV"):
            for field,key in (("ejection_ml","beat_ejection_difference_ml"),
                              ("filling_ml","beat_filling_difference_ml"),
                              ("pv_path_work_j","beat_pv_work_difference_j")):
                measure(key,a[name][field]-b[name][field])
    failed = [key for key,val in maxima.items() if val > LIMITS[key]]
    return {"schema":1,"status":"fail" if failed else "pass","failed":failed,"mode":mode,
            "scope":"synthetic matched native R/L/K cardiac beats; finite-duration drift and 0D discrete energy only; not asymptotic stability or full 1D energy",
            "beats":beats,"windows":len(times)-1,"restart_replayed":restarts,"newton_iterations":iterations,
            "start_s":START,"end_s":finish,"sha256":hashlib.sha256(data).hexdigest(),
            "maxima":maxima,"limits":LIMITS,"trajectories":summaries}


def self_test():
    pv_self_test()
    count = 0
    for K in (0.,.0002):
        for diode in (False,True):
            for dp in (-2.,-.1,0.,.1,2.):
                for old in ((0.,2.) if diode else (-2.,0.,2.)):
                    dt,R,L=.01,.03,.001
                    q=flow_oracle(dp,old,dt,R,L,K,diode)
                    a,b,c,d,err=branch_energy(dp,old,q,dt,R,L,K)
                    assert min(b,c,d)>=0. and abs(err)<1e-15
                    if diode and dp+L*old/dt<=0.:
                        assert q==0.
                    count+=1
    assert flow_oracle(-.1,2.,.01,.03,.001,.0002,True)>0.
    assert flow_oracle(-.1,0.,.01,.03,.001,.0002,True)==0.
    assert flow_oracle(-.1,0.,.01,.03,.001,.0002,False)<0.
    print("independent R/L/K projected momentum and BE energy cases:",count)


def fault_tests(data, mode):
    rows=list(csv.reader(io.StringIO(data.decode("utf-8"))))
    variants=[]
    for field,value in (("full_hq_0","-1"),("full_hq_1","999999"),("full_hp_0","1e6"),
                        ("full_work_0","1"),("full_a_0","-1"),("t0","0")):
        j=rows[0].index(field);old=rows[2][j];rows[2][j]=value
        out=io.StringIO();csv.writer(out).writerows(rows);variants.append(out.getvalue().encode())
        rows[2][j]=old
    variants.append(b"\n".join(data.splitlines()[:-1]))
    for bad in variants:
        try:
            r=audit(bad,mode)
        except ValueError:
            continue
        if r["status"]!="fail":
            raise AssertionError("corrupted inertial trajectory accepted")
    return len(variants)


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
        raise SystemExit(0)
    if len(sys.argv)!=4:
        raise SystemExit("usage: verify_native_inertial_multibeat.py inertial|quadratic input.csv audit.json")
    mode=sys.argv[1]
    data=pathlib.Path(sys.argv[2]).read_bytes()
    report=audit(data,mode)
    if report["status"]=="pass":
        report["fault_injections_rejected"]=fault_tests(data,mode)
    payload=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
    pathlib.Path(sys.argv[3]).write_text(payload+"\n",encoding="utf-8")
    print(payload)
    raise SystemExit(0 if report["status"]=="pass" else 1)
