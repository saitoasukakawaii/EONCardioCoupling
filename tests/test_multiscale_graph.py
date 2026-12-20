import copy
import json
from pathlib import Path
import sys
import unittest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"tools"))
from multiscale_graph import compile_graph

class GraphTests(unittest.TestCase):
    def setUp(self):
        self.g=json.loads((Path(__file__).resolve().parents[1]/"examples/multiscale/artery.eon").read_text())
    def test_artery(self):
        m=compile_graph(self.g)
        self.assertEqual(len(m["domains"]),3)
        self.assertEqual(len(m["junctions"]),2)
        self.assertEqual([len(j["ports"]) for j in m["junctions"]],[2,2])
        self.assertEqual(m["domains"][2]["ports"],[1,2])
    def test_serial_partition(self):
        g=self.g
        g["nodes"].append({"id":"distal","type":"TaperedVessel1D"})
        g["edges"][2]["a"]={"node":"distal","port":"out"}
        g["edges"].append({"a":{"node":"artery","port":"out"},"b":{"node":"distal","port":"in"}})
        m=compile_graph(g)
        self.assertEqual(len(m["domains"]),3)
        self.assertEqual(len(m["domains"][2]["config"]["network"]),2)
        self.assertEqual(len(m["domains"][2]["ports"]),2)
    def test_bifurcation_and_closed_loop(self):
        root=Path(__file__).resolve().parents[1]/"examples/multiscale"
        b=compile_graph(json.loads((root/"bifurcation.eon").read_text()))
        one=[d for d in b["domains"] if d["dimension"]=="1d"]
        self.assertEqual(len(one),1)
        self.assertEqual(len(one[0]["config"]["network"]),3)
        self.assertEqual(len(one[0]["ports"]),3)
        c=compile_graph(json.loads((root/"closed_loop.eon").read_text()))
        self.assertEqual(len(c["junctions"]),4)
        self.assertEqual(sum(d["dimension"]=="1d" for d in c["domains"]),2)
    def test_encapsulated_native_tree(self):
        g=self.g
        g["nodes"][2]={"id":"tree","type":"Network1D","params":{"config":{
            "blood":{"rho":1060,"mu":.004,"sigma":.5},
            "solver":{"Period":.8,"Ccfl":.5,"couplingConservativeJunctions":True},
            "network":[{"label":"root","sn":1,"tn":2,"L":.1,"M":20,"R0":.003,"E":700000,"h0":.0003,"Pd":10000,"inlet":"external"},
                       {"label":"distal","sn":2,"tn":3,"L":.1,"M":20,"R0":.003,"E":700000,"h0":.0003,"Pd":10000,"outletType":"external"}]
        }}}
        g["edges"][1]["b"]={"node":"tree","port":"n1"}
        g["edges"][2]["a"]={"node":"tree","port":"n3"}
        m=compile_graph(g)
        one=[d for d in m["domains"] if d["dimension"]=="1d"]
        self.assertEqual(len(one),1)
        self.assertEqual(len(one[0]["config"]["network"]),2)
        self.assertEqual(len(one[0]["ports"]),2)
        g["nodes"][2]["params"]["config"]["network"][0]["viscoelastic"]=True
        with self.assertRaises(ValueError):compile_graph(g)
    def test_all_compiled_networks_use_conservative_junctions(self):
        root=Path(__file__).resolve().parents[1]/"examples/multiscale"
        for path in sorted(root.glob("*.eon")):
            with self.subTest(graph=path.name):
                graph=json.loads(path.read_text())
                before=copy.deepcopy(graph)
                manifest=compile_graph(graph)
                self.assertEqual(graph,before)
                self.assertEqual(manifest["version"],1)
                networks=[d for d in manifest["domains"] if d["dimension"]=="1d"]
                self.assertTrue(networks)
                for domain in networks:
                    self.assertIs(domain["config"]["solver"]["couplingConservativeJunctions"],True)
    def test_import_requires_explicit_conservative_junctions(self):
        path=Path(__file__).resolve().parents[1]/"examples/multiscale/imported_tree.eon"
        original=json.loads(path.read_text())
        for value in (None,False,0,1,"true","false",[],{}):
            with self.subTest(value=value):
                graph=copy.deepcopy(original)
                graph["nodes"][2]["params"]["config"]["solver"]["couplingConservativeJunctions"]=value
                with self.assertRaisesRegex(ValueError,"requires explicit solver.couplingConservativeJunctions=true"):
                    compile_graph(graph)
        del original["nodes"][2]["params"]["config"]["solver"]["couplingConservativeJunctions"]
        with self.assertRaisesRegex(ValueError,"review and migrate legacy junction settings"):
            compile_graph(original)
    def test_import_still_rejects_unmapped_solver_fields(self):
        path=Path(__file__).resolve().parents[1]/"examples/multiscale/imported_tree.eon"
        graph=json.loads(path.read_text())
        graph["nodes"][2]["params"]["config"]["solver"]["couplingParallel"]=True
        with self.assertRaisesRegex(ValueError,"unsupported native solver or blood field"):
            compile_graph(graph)
    def test_import_validates_settings_before_period_comparison(self):
        path=Path(__file__).resolve().parents[1]/"examples/multiscale/imported_tree.eon"
        graph=json.loads(path.read_text())
        for bad in (None, {"hr":0}, {"hr":"75"}, {"rho":None}, {"cfl":False}):
            with self.subTest(settings=bad), self.assertRaises(ValueError):
                compile_graph({**graph,"settings":bad})
    def test_time_grid_must_be_representable(self):
        # Positive inputs can still produce an infinite period or zero windows.
        for settings in ({"hr":1e-308}, {"duration_s":1e-300,"macro_dt_s":1e100}):
            with self.subTest(settings=settings), self.assertRaises(ValueError):
                compile_graph({**self.g,"settings":settings})
    def test_chamber_timing_also_checked_behind_resistance(self):
        # Only the Liang law constrains timing, not the passive artery.
        self.g["settings"]["hr"]=10
        compile_graph(self.g)
        self.g["nodes"][0]={"id":"source","type":"Chamber"}
        with self.assertRaisesRegex(ValueError,"Liang activation timing"):
            compile_graph(self.g)
        self.g["settings"]["hr"]=75
        compile_graph(self.g)
    def test_field_budget_counts_initial_and_final_sample(self):
        self.g["nodes"][2]["params"]["M"]=4000
        settings=self.g["settings"]
        # 499 stride samples plus t=0 exactly reach the two million rows.
        settings.update(duration_s=998,macro_dt_s=1,field_stride=2)
        compile_graph(self.g)
        # An extra partial stride still emits a final sample in the runner.
        settings["duration_s"]=999
        with self.assertRaisesRegex(ValueError,"field output budget"):
            compile_graph(self.g)
    def test_periodic_phase_budget(self):
        # The total is within 200000 windows in both cases. Each phase
        # must also fit PeriodicOptions::max_steps_per_phase.
        settings=self.g["settings"]
        settings.update(hr=60,macro_dt_s=.00005,periodic={"phases":2,"max_cycles":2})
        compile_graph(self.g)
        settings["macro_dt_s"]=.00004
        with self.assertRaisesRegex(ValueError,"periodic phase"):
            compile_graph(self.g)
    def test_direct_storage(self):
        root=Path(__file__).resolve().parents[1]/"examples/multiscale"
        g=json.loads((root/"direct_storage.eon").read_text())
        m=compile_graph(g)
        self.assertEqual(sum(d["dimension"]=="storage" for d in m["domains"]),1)
        self.assertEqual(sum("storage_initial" in j for j in m["junctions"]),1)
        self.assertEqual(sum(d["dimension"]=="0d" for d in m["domains"]),1)
        g["nodes"][0]={"id":"supply","type":"Chamber","params":{}}
        self.assertEqual(sum(d["dimension"]=="storage" for d in compile_graph(g)["domains"]),1)
    def test_periodic_settings(self):
        root=Path(__file__).resolve().parents[1]/"examples/multiscale"
        g=json.loads((root/"periodic_closed_loop.eon").read_text())
        self.assertEqual(compile_graph(g)["settings"]["periodic"]["max_cycles"],60)
        for bad in ({"phases":1},{"max_cycles":201},{"relative":-1},{"flow_abs_m3_s":0},{"consecutive":21},{"unknown":1}):
            x=copy.deepcopy(g);x["settings"]["periodic"]=bad
            with self.assertRaises(ValueError):compile_graph(x)
    def test_native_coupling_controls(self):
        self.assertNotIn("coupling",compile_graph(self.g)["settings"])
        controls={"linear_solver":"sparse_gmres","abs_flow_tol_m3_s":1e-13,
                  "rel_flow_tol":1e-9,"max_iterations":30,"max_backtracks":12,
                  "gmres_restart":12,"gmres_max_iterations":100,"gmres_relative_tol":1e-9}
        g=copy.deepcopy(self.g);g["settings"]["coupling"]=controls
        self.assertEqual(compile_graph(g)["settings"]["coupling"],controls)
        for bad in (None,[],{"linear_solver":"petsc_gmres"},{"max_iterations":True},
                    {"max_iterations":0},{"gmres_restart":129},{"rel_flow_tol":-1},
                    {"abs_flow_tol_m3_s":0},{"gmres_relative_tol":float("nan")},{"waveform":"linear"}):
            g=copy.deepcopy(self.g);g["settings"]["coupling"]=bad
            with self.assertRaises(ValueError):compile_graph(g)
    def test_reject(self):
        for change in (
            lambda g:g["edges"].pop(),
            lambda g:g["nodes"][2].update(params={"M":0}),
            lambda g:g["nodes"][2].update(params={"R0":float("nan")}),
            lambda g:g["nodes"][2].update(params={"viscoelastic":True}),
            lambda g:g["edges"].append(copy.deepcopy(g["edges"][0])),
        ):
            g=copy.deepcopy(self.g);change(g)
            with self.assertRaises(ValueError):compile_graph(g)
if __name__=="__main__":unittest.main()
