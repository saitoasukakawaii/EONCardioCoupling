#!/usr/bin/env python3
"""Independent SI harmonic, RCR, signed exchange and reflection audit."""
import cmath
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

BASE, AMP, RHO, RADIUS, LENGTH = 10000., 80., 1060., .003, .09375
TAU = 1./32.
WARM, RECORD = 8, 2
AREA = math.pi*RADIUS**2
FIELDS = ("kind,hz,k,t0,t1,cells,source_pa,p_in,p_out,v_source,v_tube_in,"
          "v_tube_out,v_load,tube_before,tube_after,pc_before,pc_after,"
          "load_before,load_after,external").split(",")
# Exact discrete linear control and small-signal native approximation have
# separate, predeclared gates. Complex differences include amplitude AND phase.
SPECTRAL = {
    "linear": {"discrete_impedance_rel": 1e-5, "continuous_impedance_rel": .04,
               "reflection_complex": 1e-5, "forward_complex": 1e-5,
               "reverse_complex": 1e-5, "source_complex": 1e-5,
               "periodic_scaled": 1e-5},
    "native": {"discrete_impedance_rel": .005, "continuous_impedance_rel": .015,
               "reflection_complex": .005, "forward_complex": .15,
               "reverse_complex": .15, "source_complex": .005,
               "periodic_scaled": .01},
}
LEDGER = {"source_pressure_pa": 1e-8, "source_volume_m3": 2e-15,
          "rcr_pressure_pa": 2e-3, "rcr_port_m3": 2e-14,
          "rcr_reservoir_m3": 2e-14, "compliance_m3": 2e-12,
          "source_junction_m3": 1e-15, "load_junction_m3": 1e-15,
          "tube_balance_m3": 2e-15, "load_balance_m3": 2e-15,
          "global_balance_m3": 2e-13}


def parameters(kind):
    if kind == "linear":
        c, cells, rate = 4., 48, 2048
    elif kind == "native":
        beta = 700000.*.0003/(.003*(1.-.5**2))
        c, cells, rate = math.sqrt(beta/(2.*RHO)), 24, 8192
    else:
        raise ValueError("unsupported kind")
    z = RHO*c/AREA
    return c, cells, rate, z, .6*z, 1.4*z, TAU/(1.4*z)


def complex_value(value):
    return {"real": value.real, "imag": value.imag,
            "magnitude": abs(value), "phase_deg": math.degrees(cmath.phase(value))}


def phasor(samples, hz):
    # End-of-window pressure and BE/FV exchange divided by actual dt are
    # paired at the SAME declared sample index. No fitted time shift.
    return 2./len(samples)*sum(x*cmath.exp(-2j*math.pi*hz*t) for t,x in samples)


def spectral(record, kind, hz):
    c, _, rate, z, rp, rd, cap = parameters(kind)
    dt = 1./rate
    per = rate//hz
    def harmonic(key):
        return phasor([(r["t1"],r[key]) for r in record],hz)
    p_in,p_out = harmonic("pin"),harmonic("pout")
    q_in,q_out = harmonic("qin"),harmonic("qout")
    source = harmonic("drive")
    incident_in, reflected_in = .5*(p_in+z*q_in), .5*(p_in-z*q_in)
    incident_out, reflected_out = .5*(p_out+z*q_out), .5*(p_out-z*q_out)
    if min(abs(incident_in),abs(incident_out),abs(reflected_out),abs(source)) < .01*AMP:
        raise ValueError("unresolved incident/reflected wave")
    if abs(q_out)*z < .01*AMP:
        raise ValueError("unresolved distal flow harmonic")
    measured = p_out/q_out
    w = 2.*math.pi*hz
    z_cont = rp+rd/(1.+1j*w*rd*cap)
    z_be = rp+1./(1./rd+cap*(1.-cmath.exp(-1j*w*dt))/dt)
    g = (z_be-z)/(z_be+z)
    delay = cmath.exp(-1j*w*LENGTH/c)
    periodic = max(
        abs(a[key]-b[key])/scale
        for a,b in zip(record[:per],record[per:])
        for key,scale in (("pin",AMP),("pout",AMP),("qin",AMP/z),("qout",AMP/z)))
    obs = {"discrete_impedance_rel": abs(measured-z_be)/abs(z_be),
           "continuous_impedance_rel": abs(measured-z_cont)/abs(z_cont),
           "reflection_complex": abs(reflected_out/incident_out-g),
           "forward_complex": abs(incident_out/incident_in-delay),
           "reverse_complex": abs(reflected_in/reflected_out-delay),
           "source_complex": abs(incident_in/(.5*source)-1.),
           "periodic_scaled": periodic}
    if not all(math.isfinite(x) for x in obs.values()):
        raise ValueError("nonfinite harmonic metrics")
    failed = [key for key,val in obs.items() if val>SPECTRAL[kind][key]]
    return {"status": "fail" if failed else "pass", "failed": failed,
            "frequency_hz": hz, "wave_speed_m_s": c, "characteristic_impedance_pa_s_m3": z,
            "measured_load_impedance": complex_value(measured),
            "discrete_be_impedance": complex_value(z_be),
            "continuous_impedance": complex_value(z_cont),
            "measured_reflection": complex_value(reflected_out/incident_out),
            "discrete_reflection": complex_value(g),
            "measured_forward_transfer": complex_value(incident_out/incident_in),
            "measured_reverse_transfer": complex_value(reflected_in/reflected_out),
            "analytic_lossless_transfer": complex_value(delay),
            "metrics": obs, "limits": SPECTRAL[kind]}


def audit(data, kind):
    c,cells,rate,z,rp,rd,cap=parameters(kind)
    reader=csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames!=FIELDS:
        raise ValueError("unexpected harmonic evidence header")
    maxima=dict.fromkeys(LEDGER,0.)
    def check(key,v):
        if not math.isfinite(v):
            raise ValueError("nonfinite ledger residual")
        maxima[key]=max(maxima[key],abs(v))
    cases={}
    for hz in (16,32):
        per=rate//hz
        previous=None
        source_total=external_total=0.
        record=[]
        for k in range((WARM+RECORD)*per):
            r=next(reader,None)
            if r is None or None in r or any(v is None for v in r.values()) or (r["kind"],r["hz"],r["k"])!=(kind,str(hz),str(k)):
                raise ValueError("missing or unordered harmonic window")
            x={name:float(r[name]) for name in FIELDS[3:]}
            if not all(math.isfinite(v) for v in x.values()):
                raise ValueError("nonfinite sample")
            t,end=k/rate,(k+1)/rate
            h=end-t
            if (x["t0"],x["t1"],x["cells"])!=(t,end,cells):
                raise ValueError("unexpected harmonic grid")
            if previous is None:
                initial_tube=x["tube_before"]
                initial_load=x["load_before"]
                if abs(x["pc_before"]-BASE)>1e-6 or abs(initial_load)>1e-15:
                    raise ValueError("wrong initial load state")
                expected=LENGTH*AREA if kind=="native" else 0.
                if abs(initial_tube-expected)>1e-12:
                    raise ValueError("wrong initial tube state")
            elif (x["tube_before"],x["pc_before"],x["load_before"])!=(previous["tube_after"],previous["pc_after"],previous["load_after"]):
                raise ValueError("accepted state discontinuity")
            src=BASE+AMP*math.sin(2.*math.pi*hz*end)
            check("source_pressure_pa",x["source_pa"]-src)
            check("source_volume_m3",x["v_source"]-h*(x["p_in"]-src)/z)
            pc=(cap*x["pc_before"]/h+x["p_out"]/rp+BASE/rd)/(cap/h+1./rp+1./rd)
            check("rcr_pressure_pa",x["pc_after"]-pc)
            check("rcr_port_m3",x["v_load"]-h*(x["p_out"]-pc)/rp)
            check("rcr_reservoir_m3",x["external"]-h*(BASE-pc)/rd)
            dl=x["load_after"]-x["load_before"]
            dv=x["tube_after"]-x["tube_before"]
            check("compliance_m3",dl-cap*(x["pc_after"]-x["pc_before"]))
            check("source_junction_m3",x["v_source"]+x["v_tube_in"])
            check("load_junction_m3",x["v_load"]+x["v_tube_out"])
            check("tube_balance_m3",dv-x["v_tube_in"]-x["v_tube_out"])
            check("load_balance_m3",dl-x["v_load"]-x["external"])
            source_total+=x["v_source"];external_total+=x["external"]
            check("global_balance_m3",x["tube_after"]-initial_tube+x["load_after"]-initial_load+source_total-external_total)
            if k>=WARM*per:
                record.append({"t1":end,"pin":x["p_in"]-BASE,"pout":x["p_out"]-BASE,
                               "qin":x["v_tube_in"]/h,"qout":-x["v_tube_out"]/h,"drive":src-BASE})
            previous=x
        cases[str(hz)]=spectral(record,kind,hz)
    if next(reader,None) is not None:
        raise ValueError("extra harmonic windows")
    failed=[key for key,val in maxima.items() if val>LEDGER[key]]
    failed.extend("spectral_"+hz for hz,v in cases.items() if v["status"]!="pass")
    return {"schema":1,"scope":"synthetic "+kind+" held 0D-1D harmonic qualification",
            "status":"fail" if failed else "pass","failed":failed,
            "sha256":hashlib.sha256(data).hexdigest(),"ledger_limits":LEDGER,
            "ledger_maxima":maxima,"frequencies":cases}


def self_test():
    # Known complex traveling-wave solution, not a production solver result.
    kind,hz="linear",32
    c,_,rate,z,rp,rd,cap=parameters(kind)
    w=2.*math.pi*hz
    zb=rp+1./(1./rd+cap*(1.-cmath.exp(-1j*w/rate))*rate)
    g=(zb-z)/(zb+z)
    d=cmath.exp(-1j*w*LENGTH/c)
    fi=40.+0j
    fo=fi*d
    bo=g*fo
    bi=bo*d
    records=[]
    for k in range(RECORD*(rate//hz)):
        t=(k+1)/rate
        wave=cmath.exp(1j*w*t)
        records.append({"t1":t,"pin":((fi+bi)*wave).real,"pout":((fo+bo)*wave).real,
                        "qin":((fi-bi)/z*wave).real,"qout":((fo-bo)/z*wave).real,
                        "drive":(2.*fi*wave).real})
    if spectral(records,kind,hz)["status"]!="pass":
        raise AssertionError("exact discrete harmonic reference rejected")
    for r in records:
        r["qout"]*=-1.
    if spectral(records,kind,hz)["status"]!="fail":
        raise AssertionError("reversed distal flux accepted")
    print("harmonic phasor, complex reflection and reversed-flow rejection passed")


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
    else:
        if len(sys.argv)!=4:
            raise SystemExit("usage: verify_impedance_reflection.py linear|native evidence.csv audit.json")
        report=audit(pathlib.Path(sys.argv[2]).read_bytes(),sys.argv[1])
        result=json.dumps(report,indent=2,sort_keys=True,allow_nan=False)
        pathlib.Path(sys.argv[3]).write_text(result+"\n",encoding="utf-8")
        print(result)
        raise SystemExit(0 if report["status"]=="pass" else 1)
