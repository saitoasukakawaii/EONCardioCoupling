#!/usr/bin/env python3
"""Generate a straight elastic tube with two pressure-driven moving caps."""
import json
import pathlib
import sys
sys.path.insert(0, str(pathlib.Path(sys.argv[1]).resolve()/"cases/fsi"))
from generate_tube import generate

out=pathlib.Path(sys.argv[2])
path=generate(out,sectors=8,axial=3,radial=1,radius=.25,thickness=.05,length=1.5)
cfg=json.loads(path.read_text())
f=cfg["fsi"]
del f["inlet"]
f.update(output_interval=0,pressure=0.,dt=.004,steps=12,pressure_face_history=False)
d=f["domains"]
d["pressure_tags"]=[1,2]
for key in ("mesh_constraints","solid_constraints"):
    for item in d[key]:
        item["components"]=[0]
d["wall_supports"]=[dict(tag=14,stiffness=20.,damping=.5)]
cfg["time"]=dict(scheme="be")
path.write_text(json.dumps(cfg,indent=2)+"\n")
print(path)
