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
