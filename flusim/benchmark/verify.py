import sys,json,hashlib,base64,gzip
from pathlib import Path
from run import read_case, analyse, check_mesh, require, LIMITS, compare
def evaluate(root):
 meta=json.loads((root/'meta.json').read_text())
 job,blob,geom=read_case(Path('case.zip'))
 assert job==meta['job'] and geom==meta['geometry']
 geo=(root/'mesh/log.surfaceCheck').read_text()
 require('Surface is closed' in geo and 'Surface is not self-intersecting' in geo,'Invalid geometry')
 mesh=meta['mesh']
 mesh.update(check_mesh((root/'mesh/log.checkMesh').read_text(),(root/'mesh/constant/polyMesh/boundary').read_text()))
 assert mesh['cells']<=mesh['cellLimit']
 runs=[]
 for i,speed in enumerate(job['speeds']):
  d=root/('speed-%d'%i)
  a=analyse(d,job,geom,speed,meta['steps'],(d/'log.simpleFoam').read_text())
  print('QUALITY',root.name,a['speed'],a['cd'],a['dragN'],a['quality']['yPlus'])
  runs.append(a)
 p={key:job[key] for key in ('rho','nu','area','length','diameter')}
 p.update(inletIntensity=.01,mixingLength=.07*job['diameter'],flowDirection=[-1,0,0],momentOrigin=[0,0,0])
 lev=dict(resolution=mesh['resolution'],cells=mesh['cells'],targetSurfaceCell=mesh['targetSurfaceCell'],speeds=job['speeds'],dragN=[r['dragN'] for r in runs],**dict.fromkeys(LIMITS))
 return dict(schema='flusim.foam.results.v1',jobId=job['jobId'],status='accepted',stlSha256=job['stlSha256'],geometry=geom,physics=p,mesh=mesh,solver=dict(name='simpleFoam',distribution='OpenFOAM.com',version='2606',model='kOmegaSST',mode='steady RANS, fixed hull'),coupling=job['coupling'],refinement=dict(requested=False,converged=None,levels=[lev],limits=LIMITS),runs=runs)
if __name__=='__main__':
 prev=None
 for name in sys.argv[1:]:
  result=evaluate(Path(name))
  if prev:
   diff,details=compare(prev['runs'],result['runs']);print('DIFF',diff)
  prev=result
  b=base64.b64encode(gzip.compress(json.dumps(result).encode())).decode()
  for i in range(0,len(b),1400):print('OUT'+name+':'+b[i:i+1400])
  Path('report-'+name+'.json').write_text(json.dumps(result,indent=2))
