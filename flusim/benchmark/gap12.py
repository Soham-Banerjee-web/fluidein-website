from pathlib import Path
import base64,gzip,os,sys,json,run,sweep
j,s,b,g=sweep.read_sweep(Path('multipart.zip'))
case=Path('sweepCase')
i=int(os.environ['GRID'])
v=dict(s['conditions'][min(1,i%3)])
if i%3==2:v.update(rudderDeg=0,elevatorDeg=0,aileronDeg=0)
steps= int(os.environ['STEPS'])
if sys.argv[1]=='make':
  case.mkdir()
  m=sweep.prepare(case,j,s,b,g,v,['pilot','standard','fine','finer'][i//3],steps)
  import gap_refine
  gap_refine.apply(case,m,4)
  schemes=case/'system/fvSchemes'
  original=schemes.read_text()
  assert original.count(sweep.DEFAULT_MOMENTUM)==1
  schemes.write_text(original.replace(sweep.DEFAULT_MOMENTUM,sweep.UPWIND_MOMENTUM))
  (case/'condition.json').write_text(json.dumps(m))
  print('Case',v,m)
else:
  m=json.loads((case/'condition.json').read_text())
  surf=(case/'log.surfaceCheck').read_text()
  assert 'Surface is closed' in surf and 'Surface is not self-intersecting' in surf
  mesh=sweep.mesh_quality((case/'log.checkMesh').read_text(),(case/'constant/polyMesh/boundary').read_text(),m)
  sweep.check_attainment((case/'log.snappyHexMesh').read_text(),mesh)
  print('mesh',mesh)
  from pathlib import Path
  try:
      data=sweep.analyse(case,j,v,m,mesh,(case/'log.simpleFoam').read_text(),steps,'2606')
  except Exception as e:
      back=sweep.transpose(m['bodyToWind'])
      records={'total':sweep.solid_loads(case/'postProcessing/hullForces',steps,back)}
      records.update({key:sweep.solid_loads(case/'postProcessing'/name,steps,back) for key,name in m['loadMonitors'].items()})
      raw=json.dumps(dict(rejection=str(e),diagnostic=records,mesh=mesh))
      enc=base64.b64encode(gzip.compress(raw.encode())).decode()
      for offset in range(0,len(enc),1400):print('RESULT:'+enc[offset:offset+1400])
      raise
  (case/'point.json').write_text(json.dumps(data))
  print('QUALITY',data['forceN'],data['momentNm'],data['propellerThrustN'],data['quality'])
  raw=json.dumps(dict(row=data,sha=sweep.digest(Path("multipart.zip").read_bytes()),files=sweep.fingerprints(case)))
  enc=base64.b64encode(gzip.compress(raw.encode())).decode()
  for offset in range(0,len(enc),1400):print('RESULT:'+enc[offset:offset+1400])
