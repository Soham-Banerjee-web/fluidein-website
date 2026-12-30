import axis,run,json,sys,os,base64,gzip,hashlib
from pathlib import Path
j,b,g=run.read_case(Path('case.zip'))
m=os.environ['GRID']
case=Path('wedge')
v=float(os.getenv('SPEED','1.5'))
steps=int(os.getenv('STEPS','1600'))
if sys.argv[1]=='make':
  axis.prepare(case,j,g,v,steps)
  mesh=axis.mesh(case,j,axis.fit(b,j),m)
  print(mesh)
  (case/'hull.stl').write_bytes(b)
  (case/'meta.json').write_text(json.dumps(mesh))
else:
  mesh=json.loads((case/'meta.json').read_text())
  mesh.update(run.check_mesh((case/'log.checkMesh').read_text(),(case/'constant/polyMesh/boundary').read_text()))
  log=(case/'log.simpleFoam').read_text()
  r=run.analyse(case,j,g,v,steps,log,wedge=True)
  print('QUALITY',v,r['cd'],r['dragN'],r['wakeDeficit'],r['localProbes']['main']['deficit'],r['quality'])
  audit={p.relative_to(case).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in list(case.glob('log.*'))+list((case/'postProcessing').rglob('*')) if p.is_file()}
  raw=json.dumps({'grid':m,'mesh':mesh,'result':r,'audit':audit,'sha':j['stlSha256']})
  (case/'result.json').write_text(raw)
  data=base64.b64encode(gzip.compress(raw.encode())).decode()
  for i in range(0,len(data),1400):print('OUT10:'+data[i:i+1400])
