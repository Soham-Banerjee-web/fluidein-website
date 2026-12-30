from pathlib import Path
from foamcase import read_case,write_mesh,write_flow
import json,os,zipfile
with zipfile.ZipFile("candidates.zip") as src:
 for f in src.namelist():
  dest=Path(f[:-4])
  dest.mkdir()
  (dest/f).write_bytes(src.read(f))
  job,blob,geom=read_case(dest/f)
  root=dest/os.environ['GRID']
  steps=800
  mesh=write_mesh(root/'mesh',job,blob,geom,steps,root.name)
  for i,v in enumerate(job['speeds']):write_flow(root/('speed-%d'%i),job,geom,v,steps)
  (root/'meta.json').write_text(json.dumps(dict(job=job,geometry=geom,mesh=mesh,steps=steps)))
