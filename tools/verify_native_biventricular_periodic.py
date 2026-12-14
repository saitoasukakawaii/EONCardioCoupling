#!/usr/bin/env python3
"""Independent periodicity gate for continuous native full/reduced beat CSVs."""
import bisect
import json
import math
import pathlib
import sys

PERIOD = .8
REL = 1e-3
ABS = {"p": 1., "hp": .01, "bp": .01, "hv": .005, "bv": .005,
       "hq": .01, "bq": .01, "a": 1e-9, "f": 1e-9}
PORT_FLOW_ABS = 1e-9
NET_VOLUME_ABS = 1e-8
FLOW_PHASE_BINS = 40


def phase_grid(times, begin, end):
    if len(times) < 2 or times[0] != begin or times[-1] != end:
        raise ValueError("incomplete cycle endpoints")
    phase = [0.] + [t-begin for t in times[1:-1]] + [PERIOD]
    if any(not math.isfinite(t) for t in phase) or any(b <= a for a,b in zip(phase,phase[1:])):
        raise ValueError("invalid phase grid")
    return phase


def partition(rows, cycles):
    if type(cycles) is not int or not 3 <= cycles <= 12:
        raise ValueError("periodic validation needs 3..12 measured cycles")
    if not rows or rows[0]["t0"] != PERIOD or rows[0]["t1"] != PERIOD:
        raise ValueError("missing initial state")
    i = 0
    result = []
    for c in range(cycles):
        begin,end = PERIOD*(c+1),PERIOD*(c+2)
        start = i
        while i+1 < len(rows) and rows[i+1]["t1"] <= end:
            if rows[i+1]["t0"] != rows[i]["t1"] or rows[i+1]["t1"] <= rows[i]["t1"]:
                raise ValueError("noncontinuous trajectory")
            i += 1
        block = rows[start:i+1]
        result.append((phase_grid([r["t1"] for r in block],begin,end),block))
    if i != len(rows)-1:
        raise ValueError("unexpected trailing rows")
    return result


def linear(t, v, x):
    j = bisect.bisect_left(t,x)
    if j < len(t) and t[j] == x:
        return v[j]
    if j == 0 or j == len(t):
        raise ValueError("phase interpolation outside cycle")
    w = (x-t[j-1])/(t[j]-t[j-1])
    return (1-w)*v[j-1]+w*v[j]


def scaled(difference, amplitude, absolute):
    return abs(difference)/(absolute+REL*amplitude)


def phase_bin_means(t, v):
    """Conservatively integrate interval-mean flows into fixed phase bins."""
    means = []
    for i in range(FLOW_PHASE_BINS):
        lo,hi = PERIOD*i/FLOW_PHASE_BINS,PERIOD*(i+1)/FLOW_PHASE_BINS
        j = bisect.bisect_right(t,lo)-1
        pieces = []
        while j < len(v) and t[j] < hi:
            overlap = min(hi,t[j+1])-max(lo,t[j])
            if overlap > 0:
                pieces.append(overlap*v[j])
            j += 1
        means.append(math.fsum(pieces)/(hi-lo))
    return means


def compare_channel(t,a,u,b,absolute,interval=False):
    """Fixed amplitude scaling; state knots or conservative phase-bin flows."""
    n = int(interval)
    if len(a) != len(t)-n or len(b) != len(u)-n or not a or not b:
        raise ValueError("invalid channel shape")
    if not all(math.isfinite(x) for x in a+b):
        raise ValueError("nonfinite channel")
    if interval:
        a,b = phase_bin_means(t,a),phase_bin_means(u,b)
        amplitude = max(map(abs,a+b))
        return max((scaled(x-y,amplitude,absolute),PERIOD*(i+.5)/FLOW_PHASE_BINS)
                   for i,(x,y) in enumerate(zip(a,b)))
    amplitude = max(map(abs,a+b))
    return max((scaled(linear(t,a,x)-linear(u,b,x),amplitude,absolute),x)
               for x in sorted(set(t+u)))


def cycle(phase,block,prefix):
    states = {}
    for field,absolute in ABS.items():
        width = {"p":4,"hp":8,"bp":4,"hv":8,"bv":4,"hq":7,"bq":3,"a":8,"f":8}[field]
        for i in range(width):
            name = prefix+field+"_"+str(i)
            states[name] = ([r[name] for r in block],absolute)
    flows = {}
    volumes = []
    for i in range(8):
        name = prefix+"q_"+str(i)
        v = [r[name] for r in block[1:]]
        volumes.append(math.fsum(v))
        flows[name] = ([q/(r["t1"]-r["t0"]) for q,r in zip(v,block[1:])],PORT_FLOW_ABS)
    closure = max((scaled(v[-1]-v[0],max(map(abs,v)),at),name)
                  for name,(v,at) in states.items())
    art,ven = volumes[2],-volumes[5]
    if min(art,ven) <= 0:
        raise ValueError("nonpositive net systemic transport in a measured beat")
    for i in range(4):
        q = states[prefix+"hq_"+str(i)][0][1:]
        if not any(v > 1e-6 for v in q) or not any(v == 0. for v in q):
            raise ValueError("missing valve regime in a measured beat")
    ventricular = {}
    for label,node,inlet,outlet in (("LV",1,0,1),("RV",3,2,3)):
        p = states[prefix+"hp_"+str(node)][0]
        v = states[prefix+"hv_"+str(node)][0]
        qi = states[prefix+"hq_"+str(inlet)][0]
        qo = states[prefix+"hq_"+str(outlet)][0]
        dt = [r["t1"]-r["t0"] for r in block[1:]]
        filling = math.fsum(h*q for h,q in zip(dt,qi[1:]))
        ejection = math.fsum(h*q for h,q in zip(dt,qo[1:]))
        ventricular[label] = {"filling_ml":filling,"ejection_ml":ejection,
                              "volume_change_ml":v[-1]-v[0],
                              "pv_path_work_j":-133.322387415e-6*math.fsum(
                                  p[i]*(v[i]-v[i-1]) for i in range(1,len(v)))}
    return {"phase":phase,"states":states,"flows":flows,"volumes":volumes,
            "ventricular":ventricular,
            "closure":{"scaled_error":closure[0],"channel":closure[1]},
            "net_systemic_volume_m3":[art,ven],
            "net_transport_scaled_error":scaled(art-ven,max(art,ven),NET_VOLUME_ABS)}


def transition(a,b):
    worst = (0.,"",0.)
    for key in ("states","flows"):
        for name,(av,at) in a[key].items():
            bv,bt = b[key][name]
            if at != bt:
                raise ValueError("changed channel tolerance")
            score,phase = compare_channel(a["phase"],av,b["phase"],bv,at,key=="flows")
            if score > worst[0]:
                worst = (score,name,phase)
    vol = max(scaled(x-y,max(abs(x),abs(y)),NET_VOLUME_ABS) for x,y in zip(a["volumes"],b["volumes"]))
    return {"waveform_scaled_error":worst[0],"channel":worst[1],"phase_s":worst[2],
            "port_net_volume_scaled_error":vol}


def track(blocks,prefix):
    beats = [cycle(t,rows,prefix) for t,rows in blocks]
    pairs = [transition(a,b) for a,b in zip(beats,beats[1:])]
    # Require the last two consecutive waveform comparisons and both adjacent
    # endpoint/transport closures. Earlier transient beats are retained.
    passed = all(max(p["waveform_scaled_error"],p["port_net_volume_scaled_error"]) <= 1 for p in pairs[-2:])
    passed &= all(max(b["closure"]["scaled_error"],b["net_transport_scaled_error"]) <= 1 for b in beats[-3:])
    return {"pass":bool(passed),"transitions":pairs,
            "cycles":[{k:v for k,v in b.items() if k not in ("phase","states","flows")} for b in beats]}


def audit(data,cycles):
    from verify_native_biventricular_beat import audit as physical_audit, read, PREFIXES
    physical = physical_audit(data,cycles)
    if physical["status"] != "pass":
        return {"schema":1,"status":"fail","physical":physical,"periodic":None}
    blocks = partition(list(read(data)),cycles)
    result = {p[:-1]:track(blocks,p) for p in PREFIXES}
    return {"schema":1,"status":"pass" if all(r["pass"] for r in result.values()) else "fail",
            "scope":"coarse synthetic held-pressure periodicity of exported physical fields, not hidden solver history or clinical validation",
            "cycles":cycles,"limits":{"relative":REL,"state_abs":ABS,"port_flow_abs_m3_s":PORT_FLOW_ABS,
                                         "net_volume_abs_m3":NET_VOLUME_ABS,"consecutive_transitions":2,
                                         "flow_phase_bins":FLOW_PHASE_BINS},
            "physical":physical,"periodic":result}


def self_test():
    t=[0.,.4,.8]; u=[0.,.2,.4,.6,.8]
    assert compare_channel(t,[0.,1.,0.],u,[0.,.5,1.,.5,0.],1e-6)[0]<1e-10
    assert compare_channel(t,[0.,1.,0.],u,[0.,.6,1.1,.6,0.],1e-6)[0]>1
    assert compare_channel(t,[1.,2.],u,[1.,1.,2.,2.],1e-9,True)[0]<1e-10
    assert compare_channel(t,[1.,2.],[0.,math.nextafter(.4,.8),.8],[1.,2.],1e-9,True)[0]<1e-10
    assert math.isclose(math.fsum(phase_bin_means(t,[1.,2.]))*.8/FLOW_PHASE_BINS,1.2,abs_tol=1e-14)
    assert compare_channel(t,[1.,2.],u,[1.,2.,2.,2.],1e-9,True)[0]>1
    rows=[{"t0":.8,"t1":.8}]
    for i in range(1,4):
        rows.append({"t0":rows[-1]["t1"],"t1":.8*(i+1)})
    assert len(partition(rows,3))==3
    for bad in (rows[:-1],rows+[dict(t0=3.2,t1=3.3)], [rows[0],rows[2],rows[3]]):
        try:
            partition(bad,3)
        except ValueError:
            continue
        raise AssertionError("incomplete trajectory accepted")
    # Synthetic exported-state track tests only; these are not physical PDE evidence.
    prefix="full_"
    rows=[]
    widths={"p":4,"hp":8,"bp":4,"hv":8,"bv":4,"hq":7,"bq":3,"a":8,"f":8}
    for k in range(7):
        end=.8*(k//2+1) if k%2==0 else .8*(k//2+1)+.4
        start=rows[-1]["t1"] if rows else end
        row={"t0":start,"t1":end}
        for field,width in widths.items():
            for i in range(width):
                row[prefix+field+"_"+str(i)] = float(k%2) if field=="hq" and i<4 else 1.
        for i in range(8):
            row[prefix+"q_"+str(i)]=(end-start)*1e-6*({2:1.,5:-1.}.get(i,0.))
        rows.append(row)
    assert track(partition(rows,3),prefix)["pass"]
    rows[-2]["full_hp_1"]+=1.
    assert not track(partition(rows,3),prefix)["pass"]
    print("Periodic phase interpolation, conservative flow bins, cycle partition and synthetic track tests passed")


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
    elif len(sys.argv)==4:
        report=audit(pathlib.Path(sys.argv[1]).read_bytes(),int(sys.argv[2]))
        text=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
        pathlib.Path(sys.argv[3]).write_text(text+"\n",encoding="utf-8")
        print(text)
        raise SystemExit(0 if report["status"]=="pass" else 1)
    else:
        raise SystemExit("usage: verify_native_biventricular_periodic.py multi.csv cycles audit.json")
