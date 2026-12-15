"""Cross-check short-case volume diagnostics from the raw binary64 values."""
import csv
import json
import math
from decimal import Decimal, localcontext
from pathlib import Path
import sys


def exact(s):
    return Decimal.from_float(float(s))


def rows(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f, strict=True))


def check(root):
    manifest = json.loads((root/'manifest.json').read_bytes(), parse_float=exact)
    receipt = json.loads((root/'qualification.json').read_bytes(), parse_float=exact)
    states = rows(root/'raw/accepted_states.csv')
    faces = {(int(r['window']),r['side'],r['vessel'],r['end']):exact(r['q'])
             for r in rows(root/'raw/faces.csv')}
    checks = 0
    worst = Decimal(0)
    for side in ('full','reduced'):
        for i,d in enumerate(manifest['domains']):
            if d['dimension'] != '1d':
                continue
            for v in d['config']['network']:
                name = v['label']
                dx = v['L']/v['M']
                rec = receipt['trajectories'][side]['vessel_budgets'][name]
                errors,reverse = [],[Decimal(0),Decimal(0)]
                scale = Decimal(0)
                for k,(a,b) in enumerate(zip(states,states[1:]),1):
                    dt = exact(b['t_s'])-exact(a['t_s'])
                    # Compute inventory at each endpoint separately at 50 digits.
                    keys = [f'{side}/d{i}/{name}/{j}/a' for j in range(v['M'])]
                    first,last = [sum(exact(row[x])*dx for x in keys) for row in (a,b)]
                    flux = [dt*faces[k,side,name,end] for end in ('in','out')]
                    for j in range(2):
                        reverse[j] += max(-flux[j],0)
                    errors.append(last-first-flux[0]+flux[1])
                    scale += sum(abs(exact(b[x])-exact(a[x]))*dx for x in keys)+sum(map(abs,flux))
                    checks += 1
                differences = [abs(sum(errors)-rec['volume_residual_m3']),
                               abs(max(map(abs,errors))-rec['peak']['absolute_m3']),
                               abs(sum(map(abs,errors))-rec['sums']['absolute_volume_residual_m3'])]
                for j,term in enumerate(('inlet_reverse_m3','outlet_reverse_m3')):
                    differences.append(abs(reverse[j]-rec['sums'][term]))
                # Roundoff guard relative to local transport, not total inventory.
                if max(differences)>32*exact(math.ulp(float(scale))):
                    raise ValueError(f'{side} {name} volume summary disagrees with high precision')
                worst = max(worst,max(differences))
    if checks != 112:
        raise ValueError('expected two trajectories, seven vessels and eight windows')
    print(f'High-precision vessel checks={checks}, maximum summary discrepancy={worst:.8g} m3')


if __name__=='__main__':
    with localcontext() as ctx:
        ctx.prec = 50
        check(Path(sys.argv[1]))
