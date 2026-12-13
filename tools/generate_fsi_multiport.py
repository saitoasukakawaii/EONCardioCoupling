#!/usr/bin/env python3
"""Split a fixed upstream FSI pressure face into two independently tagged ports."""
import json
import pathlib
import shutil
import sys

source, target = (pathlib.Path(x).resolve() for x in sys.argv[1:3])
shutil.copytree(source, target)
mesh = target / "fluid.msh"
lines = mesh.read_text().splitlines()
a, b = lines.index("$Nodes"), lines.index("$EndNodes")
nodes = {int(row[0]): tuple(map(float, row[1:])) for row in (s.split() for s in lines[a+2:b])}
a, b = lines.index("$Elements"), lines.index("$EndElements")
split = 0
remaining = 0
for i in range(a+2, b):
    row = lines[i].split()
    if row[1] != "2" or int(row[2]) < 1 or row[3] != "1":
        continue
    xyz = [nodes[int(v)] for v in row[3+int(row[2]):]]
    if len(xyz) != 3 or any(abs(p[0]) > 1e-12 for p in xyz):
        raise ValueError("Unexpected upstream pressure face geometry")
    if sum(p[1] for p in xyz)/3 > .5:
        row[3] = "7"
        lines[i] = " ".join(row)
        split += 1
    else:
        remaining += 1
if not split or not remaining:
    raise ValueError("Both independent pressure ports must have faces")
a, b = lines.index("$PhysicalNames"), lines.index("$EndPhysicalNames")
if any(s.split()[:2] == ["2","7"] for s in lines[a+2:b]):
    raise ValueError("Port tag 7 already in use")
lines[a+1] = str(int(lines[a+1])+1)
lines.insert(b, '2 7 "coupling_port_2"')
mesh.write_text("\n".join(lines)+"\n")
case = target / "case.yaml"
cfg = json.loads(case.read_text())
d = cfg["fsi"]["domains"]
d["pressure_tags"] = [1, 7]
for key in ("fluid_constraints", "mesh_constraints"):
    old = next(x for x in d[key] if x["tag"] == 1)
    d[key].append({**old, "tag": 7})
case.write_text(json.dumps(cfg,indent=2)+"\n")
print(f"fixed pressure-face split: {remaining} + {split} triangles")
