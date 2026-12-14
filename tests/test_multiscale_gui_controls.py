"""Small native CLI qualification: real options, live receipts, unchanged conservation."""
import csv
import json
import math
import pathlib
import subprocess
import sys
import tempfile
import unittest

ROOT=pathlib.Path(__file__).resolve().parents[1]
RUNNER=pathlib.Path(sys.argv.pop(1)).resolve()
sys.path.insert(0,str(ROOT/"tools"))
from multiscale_graph import compile_graph

class NativeControls(unittest.TestCase):
    def test_real_options_and_telemetry(self):
        self.assertEqual(subprocess.check_output([RUNNER,"--coupling-options-version"],text=True).strip(),
                         "EON_MULTISCALE_CONTROLS_1")
        g=json.loads((ROOT/"examples/multiscale/artery.eon").read_text())
        g["settings"].update(duration_s=.004,macro_dt_s=.0004,field_stride=1)
        with tempfile.TemporaryDirectory() as d:
            p=pathlib.Path(d)
            fields=[]
            for solver in ("dense","sparse_gmres"):
                g["settings"]["coupling"]={"linear_solver":solver,"abs_flow_tol_m3_s":1e-13,"rel_flow_tol":1e-9,
                                           "gmres_relative_tol":1e-10}
                mf=p/(solver+".json");mf.write_text(json.dumps(compile_graph(g)))
                out=p/solver
                done=subprocess.run([RUNNER,mf,out],check=True,text=True,capture_output=True)
                rows=[l.split() for l in done.stdout.splitlines() if l.startswith("eon_diag transient ")]
                self.assertTrue(rows)
                last=rows[-1]
                self.assertEqual(len(last),13)
                self.assertEqual(last[2],last[3])
                self.assertAlmostEqual(float(last[6]),.004,places=14)
                self.assertGreater(int(last[8]),0)
                self.assertGreaterEqual(int(last[9]),0)
                if solver=="sparse_gmres":self.assertGreater(int(last[10]),0)
                receipt=json.loads((out/"complete.json").read_text())
                self.assertEqual(int(last[4]),receipt["accepted_steps"])
                with (out/"fields.csv").open() as stream:
                    fields.append(list(csv.DictReader(stream)))
                subprocess.run([sys.executable,ROOT/"tests/audit_multiscale_gui.py",out],check=True)
            self.assertEqual(len(fields[0]),len(fields[1]))
            for a,b in zip(*fields):
                self.assertEqual(tuple(a[k] for k in ("time_s","domain","vessel","cell")),
                                 tuple(b[k] for k in ("time_s","domain","vessel","cell")))
                for k,atol in (("pressure_pa",1e-3),("flow_m3_s",1e-10),("area_m2",1e-11)):
                    self.assertTrue(math.isclose(float(a[k]),float(b[k]),rel_tol=1e-6,abs_tol=atol),(k,a,b))
            # A hand-edited manifest is validated by the runner too.
            m=compile_graph(g);m["settings"]["coupling"]["linear_solver"]="unsupported"
            bad=p/"bad.json";bad.write_text(json.dumps(m))
            proc=subprocess.run([RUNNER,bad,p/"bad"],text=True,capture_output=True)
            self.assertNotEqual(proc.returncode,0)
            self.assertIn("Unsupported multiscale coupling linear solver",proc.stderr)
            self.assertFalse((p/"bad/complete.json").exists())

if __name__=="__main__":unittest.main()
