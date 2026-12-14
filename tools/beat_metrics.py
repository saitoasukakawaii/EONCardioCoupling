"""Independent right-endpoint BE beat metrics, with native mmHg/mL units."""
import math

PA_PER_MMHG = 133.322387415
M3_PER_ML = 1e-6


def ventricular_metrics(t, p, v, qin, qout):
    columns = (t, p, v, qin, qout)
    if len(t) < 2 or any(len(x) != len(t) for x in columns):
        raise ValueError("invalid beat waveform shape")
    if any(not math.isfinite(x) for c in columns for x in c):
        raise ValueError("nonfinite beat waveform")
    if min(v) < 0 or min(qin) < 0 or min(qout) < 0:
        raise ValueError("negative storage or unilateral valve flow")
    dt = [b-a for a,b in zip(t,t[1:])]
    if min(dt) <= 0:
        raise ValueError("non-increasing beat time")
    duration = t[-1]-t[0]
    inflow = math.fsum(h*q for h,q in zip(dt,qin[1:]))
    ejection = math.fsum(h*q for h,q in zip(dt,qout[1:]))
    dv = v[-1]-v[0]
    work = -PA_PER_MMHG*M3_PER_ML*math.fsum(
        p[i]*(v[i]-v[i-1]) for i in range(1,len(t)))
    return {"filling_ml":inflow, "ejection_ml":ejection,
            "mean_ejection_l_min":ejection*60./(1000.*duration),
            "volume_change_ml":dv, "volume_balance_error_ml":dv-inflow+ejection,
            "max_volume_ml":max(v), "min_volume_ml":min(v),
            "volume_excursion_ml":max(v)-min(v), "pv_path_work_j":work}


def self_test():
    # An intentionally nonperiodic path with a known signed PV integral.
    t=[0.,.25,.5,1.]
    p=[5.,6.,8.,10.]
    v=[10.,12.,11.,9.]
    qi=[0.,8.,0.,0.]
    qo=[0.,0.,4.,4.]
    r=ventricular_metrics(t,p,v,qi,qo)
    expected={"filling_ml":2.,"ejection_ml":3.,"mean_ejection_l_min":.18,
              "volume_change_ml":-1.,"volume_balance_error_ml":0.,
              "max_volume_ml":12.,"min_volume_ml":9.,"volume_excursion_ml":3.,
              "pv_path_work_j":16.*PA_PER_MMHG*M3_PER_ML}
    if any(not math.isclose(r[k],x,rel_tol=1e-14,abs_tol=1e-14) for k,x in expected.items()):
        raise AssertionError("right-endpoint beat metrics mismatch")
    # Filling, ejection and filling again: excursion 3 mL, ejection 1 mL.
    r=ventricular_metrics(t,p,[10.,12.,11.,13.],[0.,8.,0.,4.],[0.,0.,4.,0.])
    if r["ejection_ml"] != 1. or r["volume_excursion_ml"] != 3. or r["volume_balance_error_ml"] != 0.:
        raise AssertionError("ejection must integrate the actual valve flow")
    for bad in (([0.,.25,.25,1.],p,v,qi,qo),(t,p,v,qi,[0.,0.,-1.,4.]),
                (t,p,[10.,float('nan'),11.,9.],qi,qo),(t,p,v,qi,qo[:-1])):
        try:
            ventricular_metrics(*bad)
        except ValueError:
            continue
        raise AssertionError("invalid beat samples accepted")
    print("BE beat metrics: signed PV work, ejection, filling, nonperiodic balance and four invalid-input checks passed")


if __name__ == "__main__":
    self_test()
