"""Rigid representation sensitivity of the manufactured foil. Diagnostic only."""
from pathlib import Path
import json,sys,re
import numpy as np
import surface20
from gate32 import require
CASES=['original','indexed','cyclic','reverseOrder','quarterTurn','oblique','dyadic24']

def make(root):
    p,f,_=surface20.read(Path('sweepCase/constant/triSurface/hull.stl'))
    p,f=np.array(p),np.array(f);root.mkdir(exist_ok=True)
    (root/'original.stl').write_bytes(Path('sweepCase/constant/triSurface/hull.stl').read_bytes())
    alpha=np.deg2rad(23);beta=np.deg2rad(17)
    a,b=np.cos(alpha),np.sin(alpha);c,d=np.cos(beta),np.sin(beta)
    Q=np.array([[a,-b,0],[b,a,0],[0,0,1]])@np.array([[1,0,0],[0,c,-d],[0,d,c]])
    Ri=np.array([[0,0,1],[1,0,0],[0,1,0]])
    require(np.isclose(np.linalg.det(Q),1.) and np.allclose(Q.T@Q,np.eye(3)),'Nonrigid rotation')
    meta={}
    for name in CASES[1:]:
        points=p.copy();faces=f.copy()
        if name=='cyclic':faces=np.roll(f,1,1)
        if name=='reverseOrder':faces=f[::-1]
        if name=='quarterTurn':points=p@Ri
        if name=='oblique':points=p@Q
        if name=='dyadic24':points=np.rint(p*2**24)/2**24
        with (root/(name+'.obj')).open('w') as out:
            np.savetxt(out,points,fmt='v %.17g %.17g %.17g')
            np.savetxt(out,faces+1,fmt='f %d %d %d')
        restored=points@Q.T if name=='oblique' else points@Ri.T if name=='quarterTurn' else points
        meta[name]=dict(maxVertexShiftM=float(np.linalg.norm(restored-p,axis=1).max()),faces=len(f))
    (root/'metadata.json').write_text(json.dumps(meta,indent=2))

def review(root):
    out= json.loads((root/'metadata.json').read_text());out['original']={}
    for name in CASES:
        log=(root/(name+'.log')).read_text()
        hit=re.search('Surface is self-intersecting at ([0-9]+) locations',log)
        require('Surface is closed' in log and 'Surface has no illegal triangles' in log and
                ('Surface is not self-intersecting' in log or hit),'Incomplete surface check '+name)
        out[name].update(reportedLocations=int(hit[1]) if hit else 0)
    print('REPRESENT33',out)
    (root/'representation33.json').write_text(json.dumps(dict(trials=out,vehicleQualified=False,
        scope='Numerical sensitivity experiment. Do not substitute an alternative encoding to pass the original gate.'),indent=2))
    require(out['original']['reportedLocations']==0,'Original surface remains flagged')
if __name__=='__main__':
    if sys.argv[1]=='make':make(Path('repr33'))
    else:review(Path('repr33'))
