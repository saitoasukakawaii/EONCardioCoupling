#!/usr/bin/env python3
"""Independent comparator arithmetic, units, provenance, and failure tests."""
import hashlib
import json
import math
import pathlib
import tempfile
import unittest
from compare_waveforms import compare, compare_means, run

class Metrics(unittest.TestCase):
    def test_exact_piecewise_linear(self):
        # e(t)=2t-1 gives RMS sqrt(1/3), MAE 1/2, zero bias.
        m=compare([0.,1.],[2.,3.],[0.,.4,1.],[1.,2.2,4.],1.)
        self.assertAlmostEqual(m["rmse_si"],math.sqrt(1/3))
        self.assertAlmostEqual(m["mae_si"],.5)
        self.assertAlmostEqual(m["bias_si"],0.)
        self.assertAlmostEqual(m["linf_si"],1.)
        self.assertAlmostEqual(m["integral_error_si_s"],0.)
    def test_no_extrapolation(self):
        with self.assertRaises(ValueError):
            compare([.01,1.],[1.,2.],[0.,1.],[1.,2.],1.)
    def test_manifest_and_units(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=pathlib.Path(tmp)
            ref=p/"reference.csv";sim=p/"simulation.csv"
            ref.write_text("ms,flow,p\n0,1,100\n1000,3,120\n")
            sim.write_text("s,q,p\n0,-0.000001,13332.2387415\n0.5,-0.000002,14665.46261565\n1,-0.000003,15998.6864898\n")
            def src(file,time,unit):
                return {"file":file.name,"sha256":hashlib.sha256(file.read_bytes()).hexdigest(),
                        "source":"synthetic test, not published data","time_column":time,
                        "time_unit":unit,"phase_origin_s":0.}
            manifest={"schema":1,"case_id":"synthetic_unit_test","reference_doi":"synthetic:not-a-paper",
                      "period_s":1.,"reference":src(ref,"ms","ms"),"simulation":src(sim,"s","s"),
                      "channels":[{"name":"q","kind":"flow","reference":{"column":"flow","unit":"mL/s"},
                                   "simulation":{"column":"q","unit":"m3/s","sign":-1},
                                   "limits":{"rmse_si":1e-15}},
                                  {"name":"p","kind":"pressure","reference":{"column":"p","unit":"mmHg"},
                                   "simulation":{"column":"p","unit":"Pa"},"limits":{"linf_si":1e-8}}]}
            m=p/"case.json";m.write_text(json.dumps(manifest))
            self.assertEqual(run(m)["status"],"pass")
            manifest["channels"][0]["simulation"]["sign"]=1
            m.write_text(json.dumps(manifest))
            self.assertEqual(run(m)["status"],"fail")
            sim.write_text("tampered")
            with self.assertRaises(ValueError):
                run(m)

    def test_interval_weights(self):
        # Area under a triangle with an interior knot is 0.25 in bin 1.
        # Bin errors +3 and -1 over widths 1/4 and 3/4 cancel in volume.
        m=compare_means([0.,.125,.25,1.],[0.,2.,0.,0.],[0.,.25,1.],[4.,-1.],1.)
        self.assertAlmostEqual(m["reference_integral_si_s"],.25)
        self.assertAlmostEqual(m["integral_error_si_s"],0.)
        self.assertAlmostEqual(m["rmse_si"],math.sqrt(3))
        self.assertAlmostEqual(m["mae_si"],1.5)
        self.assertEqual(m["reference_peak_interval_s"],[0.,.25])
        self.assertNotIn("simulation_peak_phase_s",m)
        with self.assertRaises(ValueError):
            compare_means([0.,1.],[0.,1.],[-.1,.2,1.],[1.,1.],1.)

    def test_mean_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=pathlib.Path(tmp)
            def source(name,body,unit,origin):
                data=body.encode()
                (root/name).write_bytes(data)
                return dict(file=name,sha256=hashlib.sha256(data).hexdigest(),source="control",
                            time_column="t",time_unit=unit,phase_origin_s=origin)
            ref=source("ref.csv","t,q,p\n0,0,1\n.5,4,2\n1,0,3\n","s",0)
            flow=dict(column="q",unit="mL/s",sign=-1,sampling="interval_mean",interval_start_column="a")
            pressure=dict(column="p",unit="Pa")
            channels=[dict(name="Q",kind="flow",reference=dict(column="q",unit="mL/s"),
                           simulation=flow,limits=dict(rmse_si=1e-15)),
                      dict(name="P",kind="pressure",reference=pressure,simulation=pressure,
                           limits=dict(linf_si=1e-12))]
            def check(body):
                sim=source("sim.csv","t,a,q,p\n"+body,"ms",2.)
                m=root/"case.json"
                m.write_text(json.dumps(dict(schema=1,case_id="test",reference_doi="synthetic",
                                             period_s=1,reference=ref,simulation=sim,channels=channels)))
                return run(m)
            body="2000,,,1\n2250,2000,-1,1.5\n3000,2250,-2.3333333333333335,3\n"
            self.assertEqual(check(body)["status"],"pass")
            self.assertEqual(check(body.replace("-1,","1,"))["status"],"fail")
            for bad in (body.replace(",,,",",,0,"),body.replace(",2250,",",2251,"),
                        body.replace(",2250,",",2249,"),body.replace("-1,","nan,")):
                with self.assertRaises(ValueError):
                    check(bad)
            for mode in ("point","interval_means"):
                flow["sampling"]=mode
                with self.assertRaises(ValueError):
                    check(body)

if __name__=="__main__":
    unittest.main()
