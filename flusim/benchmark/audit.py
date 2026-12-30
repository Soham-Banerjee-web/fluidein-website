from pathlib import Path
import base64,gzip,json,statistics
for md in Path('.').glob('*/meta.json'):
 p=md.parent
 meta=json.loads(md.read_text())
 for f in p.glob('speed-*/postProcessing/*/*/*'):
  if f.is_file():
   lines=[s for s in f.read_text().splitlines() if s.strip() and not s.startswith('#')]
   print(f,len(lines),str(lines[-1:])[:185])
 def asrows(f):
  return [[float(x) for x in s.replace('(',' ').replace(')',' ').split()] for s in f.read_text().splitlines() if s.strip() and not s.strip().startswith('#')][-30:]
 data={}
 for f in p.glob('speed-*/postProcessing/*/*/*'):
  if not f.is_file():continue
  if f.name=='yPlus.dat':continue
  rows=asrows(f)
  if not rows:continue
  data[str(f)]={'mean':[statistics.mean(c) for c in zip(*rows)],'span':[max(c)-min(c) for c in zip(*rows)]}
 for f in p.glob('*/log.*'):
  t=f.read_text()
  if 'simpleFoam' in f.name:t=t[:1300]+'\nTime = '+'\nTime = '.join(t.split('\nTime = ')[-10:])
  data[str(f)]=t[-28000:] if f.name=='log.simpleFoam' else t[-9800:]
 for f in p.glob('mesh/constant/polyMesh/boundary'):data[str(f)]=f.read_text()
 data[str(md)]=meta
 for f in p.glob('speed-*/postProcessing/wall/*/yPlus.dat'):data[str(f)]=f.read_text()
 b=base64.b64encode(gzip.compress(json.dumps(data).encode())).decode()
 for i in range(0,len(b),1400):print('CFD09:'+b[i:i+1400])
 import run
 job=meta['job']
 m=p/'mesh'
 meta['mesh'].update(run.check_mesh((m/'log.checkMesh').read_text(),(m/'constant/polyMesh/boundary').read_text()))
 for i,speed in enumerate(job['speeds']):
  d=p/('speed-%d'%i)
  a=run.analyse(d,job,meta['geometry'],speed,meta['steps'],(d/'log.simpleFoam').read_text())
  print(a['speed'],a['cd'],a['dragN'])
  data['accepted-'+str(i)]=a
 data['mesh']=meta['mesh']
 b=base64.b64encode(gzip.compress(json.dumps({k:v for k,v in data.items() if k.startswith('accepted-') or k=='mesh'}).encode())).decode()
 for i in range(0,len(b),1400):print('PASS09:'+b[i:i+1400])
