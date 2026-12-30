from pathlib import Path
import base64,gzip,os,sys,json,run,sweep
j,s,b,g=sweep.read_sweep(Path('multipart.zip'))
case=Path('sweepCase')
i=int(os.environ['GRID'])
v=s['conditions'][i%2]
steps= int(os.environ['STEPS'])
if sys.argv[1]=='make':
  case.mkdir()
  m=sweep.prepare(case,j,s,b,g,v,['pilot','standard','fine','finer'][i//2],steps)
  if i>=0:
    schem=case/'system/fvSchemes'
    schem.write_text(schem.read_text().replace("bounded Gauss linearUpwind grad(U);","bounded Gauss upwind;"))
  (case/'condition.json').write_text(json.dumps(m))
  print('Case',v,m)
else:
  m=json.loads((case/'condition.json').read_text())
  surf=(case/'log.surfaceCheck').read_text()
  assert 'Surface is closed' in surf and 'Surface is not self-intersecting' in surf
  mesh=sweep.mesh_quality((case/'log.checkMesh').read_text(),(case/'constant/polyMesh/boundary').read_text(),m)
  sweep.check_attainment((case/'log.snappyHexMesh').read_text(),mesh)
  print('mesh',mesh)
  data=sweep.analyse(case,j,v,m,mesh,(case/'log.simpleFoam').read_text(),steps,'2606')
  (case/'point.json').write_text(json.dumps(data))
  print('QUALITY',data['forceN'],data['momentNm'],data['propellerThrustN'],data['quality'])
  raw=json.dumps(dict(row=data,sha=sweep.digest(Path("multipart.zip").read_bytes()),files=sweep.fingerprints(case)))
  enc=base64.b64encode(gzip.compress(raw.encode())).decode()
  for offset in range(0,len(enc),1400):print('OUT10:'+enc[offset:offset+1400])