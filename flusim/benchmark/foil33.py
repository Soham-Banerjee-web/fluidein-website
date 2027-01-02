"""Retriangulate only the planar caps and panels of the manufactured foil."""
from pathlib import Path
import json,math,sys
import numpy as np
from scipy.spatial import Delaunay,ConvexHull,cKDTree
import surface20,fixture20
from gate32 import require

def rebuild(case,ds=.014):
    m=json.loads((case/'condition.json').read_text())
    require(m['fixtureOnly']=='foil' and m['patches']==['hull'],'Fixture required')
    tri=case/'constant/triSurface'
    original,faces,_=surface20.read(tri/'hull.stl')
    ref,_=fixture20.foil()
    require(len(original)==len(ref) and cKDTree(original).query(ref)[0].max()<1e-7,'Unexpected source foil')
    source=np.asarray(ref[:80],np.float32).astype(float)[:,:2]
    ring=[]
    for a,b in zip(source,np.roll(source,-1,axis=0)):
        n=math.ceil(np.linalg.norm(b-a)/ds)
        ring.extend(a+(b-a)*j/n for j in range(n))
    ring=np.asarray(ring);N=len(ring)
    # Fill each convex cap without the old 0.6 m fan diagonals.
    hull=ConvexHull(source).equations
    inside=np.mgrid[0:1:ds,-.06:.06:ds].reshape(2,-1).T
    inside=inside[(inside@hull[:,:2].T+hull[:,2]).max(1)<-.64*ds]
    cap=np.vstack([ring,inside]);cells=Delaunay(cap).simplices
    layers=math.ceil(.5/ds)
    p=[(x,y,z) for z in np.linspace(-.25,.25,layers+1) for x,y in ring]
    f=[]
    for i in range(layers):
        for j in range(N):
            a=i*N+j;b=i*N+(j+1)%N
            f.extend([(a,b,b+N),(a,b+N,a+N)])
    for k,z in ((0,-.25),(layers,.25)):
        ids=list(range(k*N,(k+1)*N))+list(range(len(p),len(p)+len(inside)))
        p.extend((x,y,z) for x,y in inside)
        for q in cells:
            a,b,c=cap[q]
            if abs(np.linalg.det(np.stack([b-a,c-a])))>1e-14:f.append(tuple(ids[j] for j in q))
    f=surface20.orient(p,f)[0]
    for name in ['hull','assembly']:surface20.write(tri/(name+'.stl'),p,f)
    p,f,_=surface20.read(tri/'hull.stl')
    def volume(pts,fac):
        a,b,c=np.asarray(pts)[np.array(fac)].transpose(1,0,2)
        return float(np.einsum('ij,ij->',np.cross(a,b),c)/6)
    err=abs(volume(p,f)/volume(original,faces)-1)
    require(err<2e-6,'Volume drift')
    # A standalone foil has no neighbouring vehicle. Remove the unrelated
    # original rudder clearance. This is a wall-model diagnostic only.
    wm=m['mesh']['wallPlan13'];row=wm['patches']['hull']
    first=2*30*wm['nu']/wm['frictionVelocity']
    row.update(firstLayerM=first,minimumGapM=None,localCellM=ds,targetYPlus=30.)
    wm.update(wallMode='channel-trial-only',targetYPlus=30.,firstLayerM=first)
    m['mesh']['patchTargets']['hull']['cell']=ds
    (case/'condition.json').write_text(json.dumps(m,indent=2))
    info=dict(surfaces=len(f),spanIntervals=layers,ringNodes=N,relativeVolumeChange=err,firstHeight=first,vehicleQualified=False)
    (case/'foil33.json').write_text(json.dumps(info,indent=2))
    print('FOIL33',info)
if __name__=='__main__':rebuild(Path(sys.argv[1]))

