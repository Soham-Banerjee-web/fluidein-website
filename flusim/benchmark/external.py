"""Split jobs for the validation matrix. Add the release foam directory to PYTHONPATH."""
import json,base64,os,sys,gzip,hashlib
from pathlib import Path
import suboff,run,axis
from foamcase import write_flow,write_mesh
m=os.environ['GRID']
steps=int(os.environ['STEPS'])
i=int(os.environ['SPEED'])
z=Path('suboff-case.zip')
case=Path('experiment')
if sys.argv[1]=='make':suboff.export(z)
j,b,g=run.read_case(z)
v=j['speeds'][i]
assert axis.fit(b,j) is None
if sys.argv[1]=='make':
    mesh=write_mesh(case,j,b,g,steps,m)
    write_flow(case,j,g,v,steps)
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
        value.update(diagnosticDrag=-a[0],forceHistory=[-r[0] for r in rr],wall=run.wall_units(case/'postProcessing',steps))
        value['result']=run.analyse(case,j,g,v,steps,log('simpleFoam'),'2606')
        print('QUALITY',m,v,-a[0],mesh['cells'],value['wall'])
    except Exception as e:
        value['rejection']=type(e).__name__+' '+str(e)
        print('QUALITY REJECTED',v,value.get('diagnosticDrag'),value['rejection'])
    raw=json.dumps(value,allow_nan=False).encode()
    (case/'review.json').write_bytes(raw)
    data=base64.b64encode(gzip.compress(raw)).decode()
    for start in range(0,len(data),1400):print('OUT10:'+data[start:start+1400])
    if 'rejection' in value:sys.exit(1)