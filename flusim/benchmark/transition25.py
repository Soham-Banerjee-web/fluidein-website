"""Conforming transition audit and guarded local free-vertex relocation."""
import numpy as np
import optimize21
def improve(points,tets,boundary,shells):
    p={i:np.asarray(v,float) for i,v in points.items()};fixed={i for f,m in boundary if m for i in f}
    interface={}
    for name,(marker,off,pp,fs,n,h,columns) in shells.items():
        if columns is None:continue
        for f in fs:
            face=tuple(sorted(off+i+1 for i in f))
            c=np.array([columns[-1][i] for i in f],float);b=np.array([columns[-2][i] for i in f],float)
            normal=np.cross(c[1]-c[0],c[2]-c[0]);normal/=np.linalg.norm(normal)
            th=abs(float((c-b).mean(axis=0)@normal))
            if th<=0:raise ValueError('Zero prism exit normal thickness')
            interface[face]=(c.mean(axis=0),normal,th)
    inc={};adj={}
    for k,t in enumerate(tets):
        for i in t:inc.setdefault(i,[]).append(k)
        for i in range(4):
            f=tuple(sorted(t[:i]+t[i+1:]))
            if f in interface:
                if f in adj:raise ValueError('Locked interface has more than one core tetrahedron')
                adj[f]=(k,t[i])
    if set(adj)!=set(interface):raise ValueError('Incomplete core-to-layer face correspondence')
    def ratios():
        return {f:abs(float((p[i]-interface[f][0])@interface[f][1]))/interface[f][2] for f,(k,i) in adj.items()}
    before=ratios();moves=0;byvertex={}
    for f,(k,i) in adj.items():byvertex.setdefault(i,[]).append(f)
    # Bound runtime and do not move interface or external boundary vertices.
    for i,fs in sorted(byvertex.items(),key=lambda kv:-max(before[f] for f in kv[1]))[:2000]:
        if i in fixed:continue
        old=p[i].copy();local=np.array([tets[k] for k in inc[i]])
        initial=np.array([[p[id] for id in t] for t in local]);vol,q=optimize21.measure(initial)
        delta=[]
        for f in fs:
            c,n,h=interface[f];d=float((old-c)@n)
            goal=np.sign(d)*min(4*h,max(.5*h,abs(d)))
            delta.append((goal-d)*n)
        target=np.mean(delta,axis=0)
        if np.linalg.norm(target)==0:continue
        score=lambda:sum(abs(np.log(max(abs(float((p[i]-interface[f][0])@interface[f][1]))/interface[f][2],1e-30)) - np.clip(np.log(max(abs(float((p[i]-interface[f][0])@interface[f][1]))/interface[f][2],1e-30)),np.log(.5),np.log(4))) for f in fs)
        original=score()
        for a in (.5,.25,.125,.0625):
            p[i]=old+a*target
            v,z=optimize21.measure(np.array([[p[id] for id in t] for t in local]))
            if np.all(v*vol>0) and z.min()>=q.min()*.995 and score()<original-1e-8:moves+=1;break
        else:p[i]=old
    after=ratios()
    def summary(r):
        a=list(r.values());return dict(count=len(a),min=min(a,default=0),max=max(a,default=0),outsideTarget=sum(x<.5 or x>4 for x in a))
    return {i:tuple(v) for i,v in p.items()},dict(before=summary(before),after=summary(after),relocations=moves,unchangedInterface=True,targetHeightRatio=[.5,4])

