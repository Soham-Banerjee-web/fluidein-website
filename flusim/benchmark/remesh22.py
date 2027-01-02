"""Bounded, conforming surface remeshing by longest-edge bisection."""
from collections import Counter
import surface20 as s

def remesh(p,f,target,max_faces=180000,normals=None):
    # Every selected edge is split on both incident faces; no physical node
    # moves, and original triangles are exactly partitioned.
    p=list(p);f=list(f);initial=len(f);rounds=0
    field=list(normals) if normals is not None else None
    for _ in range(16):
        edges={tuple(sorted((a,b))) for t in f for a,b in zip(t,t[1:]+t[:1])}
        split={e for e in edges if s.norm(s.sub(p[e[0]],p[e[1]]))>target}
        if not split:break
        mids={e:len(p)+i for i,e in enumerate(sorted(split))}
        p.extend(s.mul(s.add(p[a],p[b]),.5) for a,b in sorted(split))
        if field is not None:field.extend(s.unit(s.add(field[a],field[b])) for a,b in sorted(split))
        out=[]
        for a,b,c in f:
            mid=[mids.get(tuple(sorted(e))) for e in ((a,b),(b,c),(c,a))]
            ab,bc,ca=mid
            count=sum(x is not None for x in mid)
            if count==0:out.append((a,b,c))
            elif count==3:out.extend([(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)])
            elif count==1:
                if ab is not None:out.extend([(a,ab,c),(ab,b,c)])
                elif bc is not None:out.extend([(b,bc,a),(bc,c,a)])
                else:out.extend([(c,ca,b),(ca,a,b)])
            else:
                if ab is None:out.extend([(c,ca,bc),(ca,a,b),(ca,b,bc)])
                elif bc is None:out.extend([(a,ab,ca),(ab,b,c),(ab,c,ca)])
                else:out.extend([(b,bc,ab),(bc,c,a),(bc,a,ab)])
        if len(out)>max_faces:raise ValueError('Surface refinement exceeds budget; no mesh issued')
        f=out;rounds+=1
    f,_=s.orient(p,f)
    maxedge=max(s.norm(s.sub(p[a],p[b])) for t in f for a,b in zip(t,t[1:]+t[:1]))
    if maxedge>target*(1+1e-9):raise ValueError('Surface target not attained')
    q=dict(initialFaces=initial,finalFaces=len(f),targetMaxEdgeM=target,actualMaxEdgeM=maxedge,rounds=rounds,geometryMoved=False)
    return (p,f,q,field) if field is not None else (p,f,q)
