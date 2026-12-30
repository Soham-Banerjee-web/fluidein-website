"""Split jobs for the validation matrix. Add the release foam directory to PYTHONPATH."""
import json,base64,os,sys,gzip,hashlib
from pathlib import Path
import suboff,run,axis
from foamcase import write_flow,write_mesh
m=os.environ['GRID']
steps=int(os.environ['STEPS'])
i=int(os.environ['SPEED'])
z=Path('suboff-case.zip')
case=Path('wedge')
if sys.argv[1]=='make':suboff.export(z)
j,b,g=run.read_case(z)
v=j['speeds'][1]
from foamcase import water_properties,environment
e=dict(temperatureC=25,salinityPSU=35,depthM=20,inletIntensity=.01,lengthScaleM=.03556)
e.update([dict(temperatureC=5),dict(salinityPSU=0),dict(depthM=100),dict(inletIntensity=.03),dict(lengthScaleM=.045)][i])
p=water_properties(e)
j.update(environment=e,rho=p['rho'],nu=p['nu'])
environment(j)
print('INLET',e,p)
shape=axis.ring_fit(b,j)
assert shape
if sys.argv[1]=='make':
    axis.prepare(case,j,g,v,steps,True)
    (case/'hull.stl').write_bytes(b)
    mesh=axis.mesh(case,j,shape,m)
    (case/'meta.json').write_text(json.dumps(mesh))
    print('MESH',m,v,mesh,g)
else:
    def sha(file):return hashlib.sha256(file.read_bytes()).hexdigest()
    def log(q):return (case/('log.'+q)).read_text()
    mesh=json.loads((case/'meta.json').read_text())
    value={'input':j,'geometry':g,'grid':m,'mesh':mesh,'speed':v,'steps':steps,
           'audit':{f.relative_to(case).as_posix():sha(f) for pattern in ['log.*','postProcessing/**/*','system/*','0/*','constant/polyMesh/boundary'] for f in case.glob(pattern) if f.is_file()}}
    try:
        assert 'Surface is closed' in log('surfaceCheck') and 'Surface is not self-intersecting' in log('surfaceCheck')
        mesh.update(run.check_mesh(log('checkMesh'),(case/'constant/polyMesh/boundary').read_text()))
        assert mesh['cells']<=mesh['cellLimit']
        path=run.monitor(case/'postProcessing/hullForces','force.dat')
        (a,_,_),rr=run.load_vectors(path,steps)
        import math
        factor=2*math.pi/math.sin(axis.ANGLE)
        value.update(diagnosticDrag=-a[0]*factor,forceHistory=[-r[0]*factor for r in rr],wall=run.wall_units(case/'postProcessing',steps))
        value['result']=run.analyse(case,j,g,v,steps,log('simpleFoam'),'2606',True,mesh['cells'])
        print('QUALITY',m,v,-a[0]*factor,mesh['cells'],value['wall'])
    except Exception as e:
        value['rejection']=type(e).__name__+' '+str(e)
        print('QUALITY REJECTED',v,value.get('diagnosticDrag'),value['rejection'])
    raw=json.dumps(value,allow_nan=False).encode()
    (case/'review.json').write_bytes(raw)
    data=base64.b64encode(gzip.compress(raw)).decode()
    for start in range(0,len(data),1400):print('OUT10:'+data[start:start+1400])
    if 'rejection' in value:sys.exit(1)