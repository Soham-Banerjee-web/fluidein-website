"""Compare tetra incidence with physical PLC independently of mesher face markers."""
from collections import Counter,defaultdict
import json,math
import numpy as np
import surface20
def key(f): return tuple(sorted(f))
def fs(t): return [key(t[:i]+t[i+1:]) for i in range(4)]
def audit(points,tets,reported,declared):
    inc=defaultdict(list)
    for i,t in enumerate(tets):
        if len(set(t))!=4 or any(v not in points for v in t):raise ValueError('Invalid tetra node ids')
        for f in fs(tuple(t)):inc[f].append(i)
    expected={key(f):m for f,m in declared}
    marked={key(f):m for f,m in reported if m}
    ext={f for f,a in inc.items() if len(a)==1}
    missing=set(expected)-ext;extra=ext-set(expected)
    over={f for f,a in inc.items() if len(a)>2}
    marker_diff={f for f in set(expected)|set(marked) if expected.get(f)!=marked.get(f)}
    def row(f):
        return dict(nodes=f,center=np.mean([points[v] for v in f],axis=0).tolist(),incidence=len(inc.get(f,[])),declared=expected.get(f),reported=marked.get(f),cells=inc.get(f,[]))
    q=dict(expectedFaces=len(expected),exteriorFaces=len(ext),reportedMarkedFaces=len(marked),
           missingExterior=len(missing),unexpectedExterior=len(extra),nonmanifold=len(over),markerMismatch=len(marker_diff),
           duplicateCells=len(tets)-len({tuple(sorted(t)) for t in tets}),
           missing=[row(f) for f in sorted(missing)[:500]],unexpected=[row(f) for f in sorted(extra)[:500]],
           nonmanifoldFaces=[row(f) for f in sorted(over)[:500]],markerDifferences=[row(f) for f in sorted(marker_diff)[:500]])
    q['exactExterior']=not(missing or extra or over or q['duplicateCells'])
    return q,inc,expected,missing,extra
def reconcile(points,tets,reported,declared,path):
    q,inc,expected,missing,extra=audit(points,tets,reported,declared)
    result={'before':q,'removedZeroVolumeTets':[]}
    def save():path.write_text(json.dumps(result,indent=2,allow_nan=False))
    save()
    # Only exact cancellation of a topological zero-volume artifact is allowed.
    # Never delete a finite-volume sliver or infer a missing PLC face from markers alone.
    if not q['exactExterior']:
        candidates={i for f in missing|extra for i in inc.get(f,[])}
        dead=[]
        for i in sorted(candidates):
            t=tets[i];v=surface20.volume(*(points[k] for k in t))
            if v==0.:dead.append(i)
        if dead and len(dead)<=256:
            trial=[t for i,t in enumerate(tets) if i not in set(dead)]
            after,*_=audit(points,trial,reported,declared)
            result['trial']=after
            if after['exactExterior']:
                tets=trial;result['removedZeroVolumeTets']=dead
        elif dead:result['refusal']='Too many zero-volume candidates'
    q,*_=audit(points,tets,reported,declared)
    result['after']=q
    # Relabel only if the independently reconstructed PLC equals actual exterior.
    # Conflicting nonzero labels on exterior are not silently overwritten.
    conflicts=[f for f,m in reported if m and key(f) in expected and expected[key(f)]!=m]
    result['conflictingPhysicalMarkers']=len(conflicts)
    result['passed']=bool(q['exactExterior'] and not conflicts)
    save()
    if not result['passed']:raise ValueError('PLC topology mismatch: see topology27.json')
    return tets,[(f,m) for f,m in expected.items()]

