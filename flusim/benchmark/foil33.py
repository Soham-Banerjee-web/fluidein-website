"""Retriangulate only the planar caps and panels of the manufactured foil."""
from pathlib import Path
import json,math,sys
import numpy as np
from scipy.spatial import Delaunay,ConvexHull,cKDTree
import surface20,fixture20
from gate32 import require

def rebuild(case,ds=.008):
    m=json.loads((case/'condition.json').read_text())
    require(m['fixtureOnly']=='foil' and m['patches']==['hull'],'Fixture required')
    tri=case/'constant/triSurface'
    original,faces,_=surface20.read(tri/'hull.stl')
    ref,_=fixture20.foil()
    require(len(original)==len(ref) and cKDTree(original).query(ref)[0].max()<1e-7,'Unexpected source foil')
    source=np.asarray(ref[:80],np.float32).astype(float)[:,:2]
    # Keep all 80 source corners. Bisect long straight panels, record
    # the displacement from float32 encoding and independently re-check them.
    ring=[]
    for a,b in zip(source,np.roll(source,-1,axis=0)):
        n=2**max(0,math.ceil(math.log2(np.linalg.norm(b-a)/(1.35*ds))))
        ring.extend(a+(b-a)*j/n for j in range(n))
    ring=np.asarray(ring);N=len(ring)
    drift=float(np.linalg.norm(ring.astype(np.float32)-ring,axis=1).max())
    require(drift<5e-8,'Surface quantization too large')
    # Fill each convex cap without the old 0.6 m fan diagonals.
    hull=ConvexHull(source).equations
    # Triangular packing avoids the right-angled cap lattice and its
    # ambiguous Delaunay diagonals near the cut interface.
    row=np.arange(-10,11);pitch=ds*np.sqrt(3)/2
    inside=np.array([(x+(j%2)*ds*.5,j*pitch) for j in row for x in np.arange(0.,1.,ds)])
    inside=inside[(inside@hull[:,:2].T+hull[:,2]).max(1)<-.64*ds]
    cap=np.vstack([ring,inside]);cells=Delaunay(cap).simplices
    # Shorten span steps next to each cap. Ratios <= 1.2, no rescaling.
    capSteps=[5,6,6,7,8]
    dz=np.array(capSteps+[8]*56+capSteps[::-1])/1024.
    layers=len(dz);stations=np.r_[-.25,-.25+np.cumsum(dz)]
    require(stations[-1]==.25 and np.all(dz>0),'Folded cap progression')
    p=[(x,y,z) for z in stations for x,y in ring]
    f=[]
    for i in range(layers):
        for j in range(N):
            a=i*N+j;b=i*N+(j+1)%N
            # Mirror the diagonal at the two spanwise ridges. The adjacent
            # prism centroids must lie at the same station across a sharp edge.
            if j<N//2:f.extend([(a,b,b+N),(a,b+N,a+N)])
            else:f.extend([(a,b,a+N),(b,b+N,a+N)])
    for k,z in ((0,-.25),(layers,.25)):
        ids=list(range(k*N,(k+1)*N))+list(range(len(p),len(p)+len(inside)))
        p.extend((x,y,z) for x,y in inside)
        for q in cells:
            a,b,c=cap[q]
            if abs(np.linalg.det(np.stack([b-a,c-a])))>1e-14:f.append(tuple(ids[j] for j in q))
    f=surface20.orient(p,f)[0]
    # As for the general remesher, retain assembly.stl as the source surface.
    surface20.write(tri/'hull.stl',p,f)
    p,f,_=surface20.read(tri/'hull.stl')
    with (case/'foil33.surface').open('w') as out:
        print(len(p),len(f),file=out)
        for v in p:print(*v,file=out)
        for v in f:print(*v,file=out)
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
    info=dict(mirroredPanels=True,capLattice="triangular",surfaces=len(f),spanIntervals=layers,ringNodes=N,float32DriftM=drift,relativeVolumeChange=err,firstHeight=first,vehicleQualified=False)
    (case/'foil33.json').write_text(json.dumps(info,indent=2))
    print('FOIL33',info)
def witnesses(case):
    """Locate rounded native warnings relative to existing edges. Never waive a warning."""
    import re
    p,f,_=surface20.read(case/'constant/triSurface/hull.stl')
    log=(case/'log.rebuilt').read_text()
    hit=re.search(r'Surface is self-intersecting at (\d+) locations',log)
    require(hit or 'Surface is not self-intersecting' in log,'Missing native surface verdict')
    exact=(case/'log.exact').read_text()
    require('CGAL33 triangles '+str(len(f))+' self-intersection 0' in exact,'Exact geometry check missing')
    result=dict(flagged=int(hit[1]) if hit else 0,exactSelfIntersects=False,checksAgree=not bool(hit),productionEnabled=False)
    if hit:
        xyz=np.array([list(map(float,l.split()[1:4])) for l in (case/'selfInterPoints.obj').read_text().splitlines() if l.startswith('v ')])
        require(len(xyz)==result['flagged'],'Unexpected witness count')
        p=np.array(p);f=np.asarray(f)
        v=cKDTree(p).query(xyz)[0]
        edges=np.unique(np.sort(np.c_[f.ravel(),np.roll(f,-1,axis=1).ravel()],axis=1),axis=0)
        A,B=p[edges].transpose(1,0,2)
        # The OBJ is written at six significant digits on this one-metre foil.
        # Record proximity only. Shared points alone cannot exclude an intersection.
        index=cKDTree(.5*(A+B)).query(xyz,k=64)[1]
        a=A[index];r=B[index]-a
        t=np.clip(((xyz[:,None]-a)*r).sum(2)/(r*r).sum(2),0,1)
        dist=np.linalg.norm(a+t[:,:,None]*r-xyz[:,None],axis=2).min(1)
        result.update(within1umVertex=int((v<=1e-6).sum()),within1umEdge=int((dist<=1e-6).sum()),
                      maxNearestCandidateDistanceM=float(dist.max()),farthestWitnessM=xyz[dist.argmax()].tolist())
    print('WITNESS33',result)
    (case/'witness33.json').write_text(json.dumps(result,indent=2,allow_nan=False))

if __name__=='__main__':
    if sys.argv[1]=='witnesses':witnesses(Path(sys.argv[2]))
    else:rebuild(Path(sys.argv[1]))
