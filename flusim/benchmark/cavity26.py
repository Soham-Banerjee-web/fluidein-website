"""Bounded star-cavity reconstruction; no deletion of fluid volume or locked faces."""
from collections import defaultdict,Counter
import numpy as np
import surface20, optimize21
def faces(t):return [tuple(sorted(t[:i]+t[i+1:])) for i in range(4)]
def repair(points,tets,boundary,max_repairs=256):
    p={k:tuple(v) for k,v in points.items()};ts={i:tuple(t) for i,t in enumerate(tets)}
    locked={tuple(sorted(f)) for f,m in boundary if m}
    def bad(t):
        v,q=optimize21.measure(np.asarray([p[x] for x in t]))
        return abs(float(v))<=1e-20 or float(q)<1e-10
    ids=sorted(p);ix={v:i for i,v in enumerate(ids)}
    pp=np.asarray([p[i] for i in ids]);tt=np.asarray([[ix[i] for i in t] for t in tets])
    v,q=optimize21.measure(pp[tt]);badids=set(np.flatnonzero((np.abs(v)<=1e-20)|(q<1e-10)).tolist())
    audit=dict(initialDegenerates=len(badids),initialMinimumVolume=float(np.abs(v).min()),initialMinimumMeanRatio=float(q.min()),repairedCavities=0,rejectedCavities=0,unresolved=len(badids),boundaryPreserved=False)
    if not badids:return p,list(ts.values()),dict(audit,boundaryPreserved=True)
    incidence=defaultdict(set)
    for i,t in ts.items():
        for f in faces(t):incidence[f].add(i)
    if any(len(a)>2 for a in incidence.values()) or {f for f,a in incidence.items() if len(a)==1}!=locked:raise ValueError('Raw tetra incidence disagrees with declared surface')
    nextid=len(ts);newnode=max(p)+1
    def attempt(cavity):
        count=Counter(f for i in cavity for f in faces(ts[i]))
        if any(n>2 for n in count.values()):return None
        surf=[f for f,n in count.items() if n==1]
        vid=sorted({v for f in surf for v in f});P=np.array([p[v] for v in vid]);o=P.mean(axis=0);scale=np.ptp(P,axis=0).max()
        if scale<=0:return None
        X=(P-o)/scale;idx={v:i for i,v in enumerate(vid)}
        try:of,_=surface20.orient(X.tolist(),[tuple(idx[v] for v in f) for f in surf])
        except ValueError:return None
        A=np.asarray(X[np.array(of)]);N=np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]);mag=np.linalg.norm(N,axis=1)
        if np.any(mag<1e-14):return None
        N/=mag[:,None];rhs=np.einsum('ij,ij->i',N,A[:,0])
        # Maximise inscribed clearance to certify the cavity is star-shaped.
        try:
            from scipy.optimize import linprog
            sol=linprog([0,0,0,-1],A_ub=np.c_[N,np.ones(len(N))],b_ub=rhs,bounds=[(None,None)]*4,method='highs')
            if not sol.success or sol.x[3]<=1e-10:return None
            x=sol.x[:3]
        except ImportError:
            # Accept a centroid only if all signed face clearances are positive.
            x=np.zeros(3)
            if np.min(rhs-N@x)<=1e-10:return None
        center=tuple(o+scale*x)
        oriented=[tuple(vid[i] for i in f) for f in of]
        cv=np.asarray([surface20.volume(*(p[i] for i in ts[k])) for k in cavity]);old=float(np.abs(cv).sum())
        newv=[]
        for f in oriented:
            vol=surface20.volume(*(p[i] for i in f),center)
            vv,qual=optimize21.measure(np.array([*(p[i] for i in f),center]))
            if abs(vol)<=1e-20 or float(qual)<1e-10:return None
            newv.append(abs(vol))
        if not np.isclose(sum(newv),old,rtol=1e-8,atol=1e-22):return None
        return center,oriented
    blocked=set()
    surface_nodes={i for f in locked for i in f}
    from itertools import combinations
    def star(seed,vertices):
        found={seed};todo=[seed]
        while todo:
            i=todo.pop()
            for f in faces(ts[i]):
                if not vertices.issubset(f):continue
                for j in incidence[f]-found:
                    found.add(j);todo.append(j)
                    if len(found)>256:return set()
        return found
    audit['starRepairs']=0
    for _ in range(max_repairs):
        if not badids:break
        available=badids-blocked
        if not available:break
        seed=min(available);chosen=None;cavity={seed}
        for rings in range(1,5):
            cavity|={k for i in list(cavity) for f in faces(ts[i]) for k in incidence[f]}
            if len(cavity)>256:break
            chosen=attempt(cavity)
            if chosen:break
        if not chosen:
            for vertices in [(x,) for x in ts[seed] if x not in surface_nodes]+list(combinations(ts[seed],2)):
                cavity=star(seed,set(vertices))
                if len(cavity)<2:continue
                chosen=attempt(cavity)
                if chosen:
                    audit['starRepairs']+=1
                    break
        if not chosen:
            audit['rejectedCavities']+=1;blocked.add(seed);continue
        center,fs=chosen;p[newnode]=center
        for i in cavity:
            for f in faces(ts[i]):incidence[f].discard(i)
            del ts[i]
        badids-=cavity;blocked.clear()
        for f in fs:
            t=tuple(f)+(newnode,)
            if surface20.volume(*(p[i] for i in t))<0:t=(t[0],t[2],t[1],t[3])
            ts[nextid]=t
            for face in faces(t):incidence[face].add(nextid)
            nextid+=1
        newnode+=1;audit['repairedCavities']+=1
    audit['unresolved']=len(badids)
    audit['remaining']=[dict(cell=i,nodes=ts[i],xyz=[list(p[v]) for v in ts[i]],wallNodes=sum(v in surface_nodes for v in ts[i])) for i in sorted(badids)[:100]]
    used={v for t in ts.values() for v in t}
    p={k:v for k,v in p.items() if k in used}
    active={f:a for f,a in incidence.items() if a}
    audit['boundaryPreserved']=(all(len(a)<=2 for a in active.values()) and {f for f,a in active.items() if len(a)==1}==locked)
    return p,list(ts.values()),audit
