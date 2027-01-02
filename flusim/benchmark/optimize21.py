"""Adaptive21 local tetra remedies: fixed boundary, volume-preserving quality improvements."""
from collections import defaultdict
import numpy as np
import surface20 as s

def measure(p):
    p=np.asarray(p,float)
    a,b,c,d=np.moveaxis(p,-2,0)
    vol=np.einsum('...i,...i->...',np.cross(b-a,c-a),d-a)/6
    edges=sum(np.sum((p[...,i,:]-p[...,j,:])**2,axis=-1) for i in range(4) for j in range(i))
    return vol,12*(3*np.abs(vol))**(2/3)/np.maximum(edges,1e-100)

def improve(points,tets,boundary,passes=3):
    ids=sorted(points); index={v:i for i,v in enumerate(ids)}
    p=np.asarray([points[i] for i in ids],float)
    t=np.asarray([[index[v] for v in a] for a in tets],int)
    vol,q=measure(p[t]); flip=vol<0;t[flip]=t[flip][:,[0,2,1,3]]
    if np.any(vol==0):raise ValueError('Zero-volume input')
    fixed={index[i] for f,m in boundary if m for i in f}
    start=p.copy()
    def stats():
        v,q=measure(p[t]);return dict(minQuality=float(q.min()),slivers=int(np.sum(q<.05)),negative=int(np.sum(v<=0)),cells=len(t))
    before=stats();moves=0;swaps=0
    inc=[[] for _ in p];neighbors=[set() for _ in p]
    for k,row in enumerate(t):
        for i in row:inc[i].append(k);neighbors[i].update(row)
    # Only move interior points when every incident signed volume stays positive
    # and the worst local mean ratio does not decrease.
    for _ in range(passes):
        _,q=measure(p[t])
        candidates=set(t[q<.30].ravel())-fixed
        ordered=sorted(candidates,key=lambda i:min(q[inc[i]]))[:16000]
        for i in ordered:
            if not inc[i]:continue
            cells=t[inc[i]]; old=p[i].copy();vv,qq=measure(p[cells])
            target=p[list(neighbors[i]-{i})].mean(axis=0)
            for alpha in (.5,.25,.125):
                p[i]=old+alpha*(target-old)
                v,z=measure(p[cells])
                if np.all(v>0) and z.min()>qq.min()+1e-7 and z.mean()>=qq.mean()*.995:
                    moves+=1;break
            else:p[i]=old
    # 2-to-3 local reconnection of a convex two-tet cavity, preserving its external faces.
    # Reject existing opposite edges, volume changes, and non-improving swaps.
    _,q=measure(p[t]);faces=defaultdict(list);edges=set()
    for k,row in enumerate(t):
        for i in range(4):
            faces[tuple(sorted(np.delete(row,i)))].append(k)
            for j in range(i):edges.add(tuple(sorted((row[i],row[j]))))
    used=set();repl=[]
    for k in np.argsort(q)[:min(3000,len(t))]:
        if q[k]>=.10 or k in used:continue
        for i in range(4):
            face=tuple(sorted(np.delete(t[k],i))); pair=faces[face]
            if len(pair)!=2:continue
            l=pair[0] if pair[1]==k else pair[1]
            if l in used:continue
            a=int(t[k,i]); b=next(int(x) for x in t[l] if x not in face)
            edge=tuple(sorted((a,b)))
            if a==b or edge in edges:continue
            v0,z0=measure(p[t[[k,l]]]); x,y,z=face
            new=np.asarray([(a,b,x,y),(a,b,y,z),(a,b,z,x)])
            v,zq=measure(p[new])
            if np.any(np.abs(v)<=1e-25) or not np.isclose(np.abs(v).sum(),v0.sum(),rtol=1e-9,atol=1e-22):continue
            if zq.min()<=z0.min()+1e-6:continue
            new[v<0]=new[v<0][:,[0,2,1,3]]
            used.update((k,l));edges.add(edge);repl.extend(new);swaps+=1;break
    if used:t=np.concatenate((t[[i for i in range(len(t)) if i not in used]],np.asarray(repl)),axis=0)
    after=stats()
    if after['negative'] or any(not np.array_equal(p[i],start[i]) for i in fixed):raise ValueError('Optimization violated boundary or volume guard')
    return {v:tuple(p[i]) for i,v in enumerate(ids)},[tuple(ids[i] for i in a) for a in t],dict(before=before,after=after,acceptedMoves=moves,acceptedSwaps=swaps,fixedBoundaryNodes=len(fixed))
