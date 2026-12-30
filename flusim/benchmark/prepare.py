import json
from pathlib import Path
from foamcase import read_case,write_mesh,write_flow
job,blob,geom=read_case(Path('case.zip'))
root=Path('standard')
steps=800
mesh=write_mesh(root/'mesh',job,blob,geom,steps,root.name)
for i,v in enumerate(job['speeds']):write_flow(root/('speed-%d'%i),job,geom,v,steps)
(root/'meta.json').write_text(json.dumps(dict(job=job,geometry=geom,mesh=mesh,steps=steps)))
