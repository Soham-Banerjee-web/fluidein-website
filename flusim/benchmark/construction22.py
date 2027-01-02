"""Topology-first local repair; never changes physical boundary triangles."""
from collections import Counter
import numpy as np
import surface20 as s

def faces(t):return [tuple(sorted(t[:i]+t[i+1:])) for i in range(4)]

def repair_box_corners(points,tets,boundary,include_walls=False):
    # Repair only exterior far-field edge/corner cells. Keep wall-adjacent
    # cells unchanged for the separate surface/BL construction study.
    pts=dict(points);out=[];tagged={tuple(sorted(f)):m for f,m in boundary if m}
    before=Counter();after=Counter();repaired=0;maxid=max(pts)
    def positive(t):
        v=s.volume(*(pts[k] for k in t))
        if abs(v)<=1e-25:raise ValueError('Degenerate repair tetrahedron')
        return t if v>0 else (t[0],t[2],t[1],t[3])
    for raw in tets:
        t=positive(tuple(raw)); bf=[tagged[f] for f in faces(t) if f in tagged];before[len(bf)]+=1
        if len(bf)>=2 and (include_walls or all(m in (1,2,3) for m in bf)):
            maxid+=1;pts[maxid]=tuple(np.mean([pts[k] for k in t],axis=0))
            new=[positive(tuple(f)+(maxid,)) for f in faces(t)]
            oldv=s.volume(*(pts[k] for k in t));newv=sum(s.volume(*(pts[k] for k in a)) for a in new)
            if not np.isclose(oldv,newv,rtol=1e-10,atol=1e-23):raise ValueError('Corner repair changed volume')
            out.extend(new);repaired+=1
        else:out.append(t)
    # Verify original boundary and internal face incidence, not just counts.
    counts=Counter(f for t in out for f in faces(t))
    if any(n not in (1,2) for n in counts.values()):raise ValueError('Non-manifold tetra mesh after repair')
    if {f for f,n in counts.items() if n==1}!=set(tagged):raise ValueError('Boundary connectivity changed')
    for t in out:after[sum(f in tagged for f in faces(t))]+=1
    return pts,out,dict(repairedMultiBoundaryCells=repaired,repairedFarfieldCells=repaired if not include_walls else None,beforeBoundaryFaceHistogram=dict(before),afterBoundaryFaceHistogram=dict(after),boundaryPreserved=True,scope='topological repair; numerical quality still needs OpenFOAM check')
