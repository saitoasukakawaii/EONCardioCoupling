"""Analytic work signs and retained evidence refusal tests."""
import csv
import io
import json
import math
import unittest
from pathlib import Path

import audit_chamber_work as pv


class ChamberTests(unittest.TestCase):
    def test_closed_rectangle(self):
        # Fill at 1 kPa, eject at 4 kPa. Vertical legs have no boundary work.
        nodes = [(1000.,1e-4),(1000.,2e-4),(4000.,2e-4),(4000.,1e-4),(1000.,1e-4)]
        work = []
        for (p,v),(q,w) in zip(nodes,nodes[1:]):
            terms,_ = pv.window(p,q,v,w,p/v,q/w,0.,.5,max(0.,2*(w-v)),max(0.,2*(v-w)))
            work.append(terms)
        for j in (0,1,2):
            self.assertAlmostEqual(math.fsum(row[j] for row in work),.3)
        self.assertAlmostEqual(math.fsum(row[3]-row[4] for row in work),.3)

    def test_open_interval(self):
        terms,_ = pv.window(1000.,2000.,1e-4,2e-4,1e7,1e7,0.,1.,1e-4,0.)
        self.assertAlmostEqual(terms[0],-.2)
        self.assertAlmostEqual(terms[1],-.15)
        self.assertAlmostEqual(terms[4],.05)

    def test_bad_inputs(self):
        args = [1000.,2000.,1e-4,2e-4,1e7,1e7,0.,1.,1e-4,0.]
        for idx,value in [(0,0.),(1,math.nan),(7,0.),(8,0.),(9,1.)]:
            bad = list(args)
            bad[idx] = value
            with self.assertRaises(ValueError):
                pv.window(*bad)


def retained_controls(root):
    manifest = (root/'manifest.json').read_bytes()
    source = (root/'raw/accepted_states.csv').read_bytes()
    receipt = (root/'qualification.json').read_bytes()
    trace,summary = pv.extract(manifest,source,receipt,True)
    rows = list(csv.DictReader(io.StringIO(trace.decode())))
    pv.need(len(rows)==72 and sum(r['work_out_be_j']=='' for r in rows)==8,'short trace coverage')
    pv.need(summary['scope']=='short interval','wrong short label')
    for field,value,msg in [('full/d0/LV/p','0','pressure law'),
                            ('reduced/d4/TV/q','1','flow imbalance'),
                            ('phase','3','phase boundary'),('window','99','window order')]:
        table = list(csv.reader(io.StringIO(source.decode())))
        table[3][table[0].index(field)] = value
        out = io.StringIO()
        csv.writer(out).writerows(table)
        changed = out.getvalue().encode()
        q = json.loads(receipt)
        q['input_sha256']['accepted_states.csv'] = pv.base.sha(changed)
        try:
            pv.extract(manifest,changed,json.dumps(q).encode(),True)
        except ValueError as exc:
            pv.need(msg in str(exc),'unexpected rejection '+str(exc))
        else:
            raise AssertionError('corrupted chamber evidence accepted')
    print('Four rehashed corruptions rejected and 72 short samples verified')


if __name__=='__main__':
    import sys
    if len(sys.argv)==2:
        retained_controls(Path(sys.argv[1]))
    else:
        unittest.main()
