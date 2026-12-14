#!/usr/bin/env python3
"""Independent multi-territory closed-loop volume and flow partition audit."""
import csv
import hashlib
import io
import json
import math
import pathlib
import sys

PERIOD, WINDOWS, PHASES = .8, 2000, 40
VESSELS = (("aorta", .06, 12), ("artery1", .08, 16), ("artery2", .1, 20),
           ("vein1", .08, 16), ("vein2", .1, 20))
PARTS = ("heart", "fv", "bed1", "bed2")
PORTS = ("h_a","h_v","aorta","a1","a2","v1_in","v1_out","v2_in","v2_out",
         "b1_a","b1_v","b2_a","b2_v")
JUNCTIONS = (("h_a","aorta"), ("a1","b1_a"), ("a2","b2_a"),
             ("b1_v","v1_in"), ("b2_v","v2_in"), ("v1_out","v2_out","h_v"))
DOMAINS = (PORTS[:2], PORTS[2:9], PORTS[9:11], PORTS[11:])
PRESSURES = ("p_aorta","p_artery1","p_artery2","p_vein1","p_vein2","p_return")
EXTERNAL = ("ext_heart","ext_bed1","ext_bed2")
HEART = ("heart_lv_ml","heart_rv_ml","heart_lv_mmhg","heart_rv_mmhg")
FIELDS = ["k","t0","t1","rejected"] + [f"{p}_{s}" for p in PARTS for s in ("before","after")] + list(PORTS+PRESSURES+EXTERNAL+HEART)
CELL_FIELDS = "phase,time_s,vessel,cell,area_m2,flow_m3_s".split(",")
LIMITS = {"domain_m3":1e-12, "junction_m3":1e-12, "global_m3":1e-10,
          "field_inventory_m3":2e-12, "arterial_network_m3":1e-10,
          "vein_inventory_m3":1e-10, "regional_balance_m3":1e-10,
          "external_m3":0.}


def records(data, header):
    reader=csv.DictReader(io.StringIO(data.decode("utf-8")))
    if reader.fieldnames!=header:
        raise ValueError("unexpected evidence header")
    for row in reader:
        if None in row or any(v is None for v in row.values()):
            raise ValueError("invalid evidence row")
        yield row


def numbers(row, names):
    x={name:float(row[name]) for name in names}
    if not all(math.isfinite(v) for v in x.values()):
        raise ValueError("nonfinite evidence")
    return x


def phase_time(phase):
    return PERIOD*((phase*(WINDOWS//PHASES))/WINDOWS)


def audit(ledger_data, field_data):
    maxima=dict.fromkeys(LIMITS,0.)
    def measure(key,value):
        if not math.isfinite(value):
            raise ValueError("nonfinite independently reconstructed residual")
        maxima[key]=max(maxima[key],abs(value))
    ledger=iter(records(ledger_data,FIELDS))
    last=0.
    previous=None
    cumulative=dict.fromkeys(PORTS,0.)
    receipts=[]
    heart_samples={key:[] for key in HEART}
    steps=rejected=0
    for k in range(WINDOWS):
        target=PERIOD*((k+1)/WINDOWS)
        while last<target:
            row=next(ledger,None)
            if row is None or row["k"]!=str(k):
                raise ValueError("missing or out-of-order accepted macro-window")
            x=numbers(row,FIELDS[1:])
            if x["t0"]!=last or not last<x["t1"]<=target or x["rejected"]<0 or not x["rejected"].is_integer():
                raise ValueError("accepted clock or retry count invalid")
            before=[x[p+"_before"] for p in PARTS]
            after=[x[p+"_after"] for p in PARTS]
            if min(before+after)<=0.:
                raise ValueError("nonpositive domain inventory")
            if previous is None:
                initial=before[:]
                receipts.append((initial[:],cumulative.copy()))
            elif before!=previous:
                raise ValueError("domain inventory history discontinuity")
            for i,ports in enumerate(DOMAINS):
                measure("domain_m3",after[i]-before[i]-math.fsum(x[p] for p in ports))
            for ports in JUNCTIONS:
                measure("junction_m3",math.fsum(x[p] for p in ports))
            measure("global_m3",math.fsum(after)-math.fsum(initial))
            for key in EXTERNAL:
                measure("external_m3",x[key])
            for p in PORTS:
                cumulative[p]+=x[p]
            for key in HEART:
                heart_samples[key].append(x[key])
            if min(x["heart_lv_ml"],x["heart_rv_ml"])<=0.:
                raise ValueError("nonpositive ventricular volume")
            previous,last=after,x["t1"]
            steps+=1
            rejected+=int(x["rejected"])
            if steps>10000:
                raise ValueError("accepted window count exceeds fixture bound")
        if (k+1)%(WINDOWS//PHASES)==0:
            receipts.append((previous[:],cumulative.copy()))
    if next(ledger,None) is not None or last!=PERIOD or steps<WINDOWS or len(receipts)!=PHASES+1:
        raise ValueError("incomplete closed-loop ledger")
    cell_rows=iter(records(field_data,CELL_FIELDS))
    phase_partitions=[]
    for phase in range(PHASES+1):
        vessel_volumes={}
        for label,length,cells in VESSELS:
            areas=[]
            for cell in range(cells):
                row=next(cell_rows,None)
                if row is None or (row["phase"],row["vessel"],row["cell"])!=(str(phase),label,str(cell)):
                    raise ValueError("missing or out-of-order native cell")
                x=numbers(row,("time_s","area_m2","flow_m3_s"))
                if x["time_s"]!=phase_time(phase) or x["area_m2"]<=0.:
                    raise ValueError("invalid cell phase or area")
                areas.append(x["area_m2"])
            vessel_volumes[label]=length/cells*math.fsum(areas)
        vols,ports=receipts[phase]
        measure("field_inventory_m3",math.fsum(vessel_volumes.values())-vols[1])
        arterial=math.fsum(vessel_volumes[name] for name in ("aorta","artery1","artery2"))
        if phase==0:
            initial_arterial=arterial
            initial_veins=[vessel_volumes["vein1"],vessel_volumes["vein2"]]
        measure("arterial_network_m3",arterial-initial_arterial-math.fsum(ports[p] for p in ("aorta","a1","a2")))
        region_receipts=[]
        for i in (1,2):
            vein=vessel_volumes[f"vein{i}"]
            dv=vein-initial_veins[i-1]
            measure("vein_inventory_m3",dv-ports[f"v{i}_in"]-ports[f"v{i}_out"])
            storage=vols[i+1]-initial[i+1]+dv
            arterial_in=ports[f"b{i}_a"]
            venous_return=-ports[f"v{i}_out"]
            measure("regional_balance_m3",storage-arterial_in+venous_return)
            region_receipts.append({"arterial_in_m3":arterial_in,"venous_return_m3":venous_return,
                                    "regional_storage_change_m3":storage,"vein_volume_m3":vein})
        phase_partitions.append({"phase":phase,"time_s":phase_time(phase),"regions":region_receipts,
                                 "arterial_volume_m3":arterial})
    if next(cell_rows,None) is not None:
        raise ValueError("unexpected extra cell samples")
    inflows=[cumulative["b1_a"],cumulative["b2_a"]]
    returns=[-cumulative["v1_out"],-cumulative["v2_out"]]
    if min(inflows+returns)<=0. or min(-cumulative["h_a"],cumulative["h_v"])<=0.:
        raise ValueError("nonpositive net cardiac or regional transport")
    excursions={key:max(v)-min(v) for key,v in heart_samples.items()}
    if min(excursions["heart_lv_ml"],excursions["heart_rv_ml"])<=0.:
        raise ValueError("nonpulsatile ventricular volumes")
    failed=[key for key,value in maxima.items() if value>LIMITS[key]]
    return {"schema":1,"scope":"synthetic two-territory native 0D-1D one-beat numerical qualification",
            "status":"fail" if failed else "pass","failed":failed,
            "ledger_sha256":hashlib.sha256(ledger_data).hexdigest(),
            "fields_sha256":hashlib.sha256(field_data).hexdigest(),
            "accepted_windows":steps,"rejected_attempts":rejected,"period_s":PERIOD,
            "initial_total_volume_m3":math.fsum(initial),"final_total_volume_m3":math.fsum(previous),
            "limits":LIMITS,"maxima":maxima,
            "cardiac_aortic_outflow_m3":-cumulative["h_a"],"cardiac_venous_return_m3":cumulative["h_v"],
            "regional_arterial_inflow_m3":inflows,"regional_venous_return_m3":returns,
            "regional_arterial_fraction":[v/math.fsum(inflows) for v in inflows],
            "regional_venous_fraction":[v/math.fsum(returns) for v in returns],
            "ventricular_excursions":excursions,"phase_partitions":phase_partitions}


def self_test():
    # Constant transport and inventory are a constructed arithmetic control,
    # not a simulated cardiac cycle; exercise both branch and merge signs.
    a,b=2e-10,1e-10
    exchanges=[-(a+b),a+b,a+b,-a,-b,a,-a,b,-b,a,-a,b,-b]
    fv=math.fsum(length*1e-5 for _,length,_ in VESSELS)
    raw=io.StringIO();writer=csv.writer(raw);writer.writerow(FIELDS)
    for k in range(WINDOWS):
        t0,t1=PERIOD*(k/WINDOWS),PERIOD*((k+1)/WINDOWS)
        writer.writerow([k,t0,t1,0,1e-4,1e-4,fv,fv,2e-4,2e-4,1e-4,1e-4]+exchanges+
                        [10000,10000,10000,1000,1000,1000,0,0,0,40+k*.001,30+k*.001,10,8])
    cell=io.StringIO();writer=csv.writer(cell);writer.writerow(CELL_FIELDS)
    for phase in range(PHASES+1):
        for label,_,n in VESSELS:
            for j in range(n):
                writer.writerow([phase,phase_time(phase),label,j,1e-5,1e-6])
    data=raw.getvalue().encode();fields=cell.getvalue().encode()
    if audit(data,fields)["status"]!="pass":
        raise AssertionError("consistent arithmetic ledger rejected")
    r=list(csv.reader(io.StringIO(data.decode())))
    r[1][FIELDS.index("v2_out")]=str(b)
    out=io.StringIO();csv.writer(out).writerows(r)
    if audit(out.getvalue().encode(),fields)["status"]!="fail":
        raise AssertionError("corrupted venous merge accepted")
    try:
        audit(data,b"\n".join(fields.splitlines()[:-1]))
    except ValueError:
        pass
    else:
        raise AssertionError("truncated field evidence accepted")
    print("multiterritory ledger, merge sign and missing field rejection passed")


if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]:
        self_test()
    else:
        if len(sys.argv)!=4:
            raise SystemExit("usage: verify_native_multiterritory.py ledger.csv fields.csv audit.json")
        result=audit(pathlib.Path(sys.argv[1]).read_bytes(),pathlib.Path(sys.argv[2]).read_bytes())
        report=json.dumps(result,indent=2,sort_keys=True,allow_nan=False)
        pathlib.Path(sys.argv[3]).write_text(report+"\n",encoding="utf-8")
        print(report)
        raise SystemExit(0 if result["status"]=="pass" else 1)
