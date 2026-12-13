#!/usr/bin/env python3
"""Independent comparator arithmetic, units, provenance, and failure tests."""
import hashlib
import json
import math
import pathlib
import tempfile
import unittest
from compare_waveforms import compare, run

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

if __name__=="__main__":
    unittest.main()
