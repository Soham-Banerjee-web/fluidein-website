"""Structured sections derived from STL plane intersections or NASA wall coordinates."""
from pathlib import Path
import numpy as np,json,sys
import surface20 as surf

def section(path,span=2):
    p,f,_=surf.read(path);p=np.asarray(p);z=(p[:,span].min()+p[:,span].max())/2
    nodes={};edges=set()
    for tri in p[np.asarray(f)]:
        hits=set()
        for a,b in zip(tri,np.roll(tri,-1,axis=0)):
            if (a[span]<=z)<(b[span]<=z) or (a[span]<=z)>(b[span]<=z):
                v=a+(z-a[span])/(b[span]-a[span])*(b-a)
                key=tuple(np.round(np.delete(v,span),10));nodes[key]=key;hits.add(key)
        if len(hits)==2:edges.add(tuple(sorted(hits)))
    adj={k:[] for k in nodes}
    for a,b in edges:adj[a].append(b);adj[b].append(a)
    if not adj or any(len(v)!=2 for v in adj.values()):raise ValueError('Section is not a closed contour')
    start=min(adj);seq=[start]
    while True:
        nxt=next(v for v in adj[seq[-1]] if len(seq)==1 or v!=seq[-2])
        if nxt==start:break
        if nxt in seq:raise ValueError('Branching section')
        seq.append(nxt)
    if len(seq)!=len(adj):raise ValueError('Multiple contours')
    # Local positive x follows the incoming flow, from the nose toward the stern.
    a=np.array(seq+[start]);a[:,0]*=-1
    return a,z

def cgrid(wall,n,ny,first,radius,wake_length):
    wall=np.array(wall,float);chord=np.ptp(wall[:,0]);le=np.argmin(wall[:,0])
    if chord<=0 or not 0<le<len(wall)-1 or np.linalg.norm(wall[0]-wall[-1])>chord*1e-6:raise ValueError('Invalid trailing edge')
    wall[-1]=wall[0]
    if wall[:le,1].mean()<wall[le:,1].mean():wall=wall[::-1];le=len(wall)-1-le
    halves=[wall[:le+1][::-1],wall[le:]]
    g=np.linspace(0,1,n+1);u=.5*(1-np.cos(g*np.pi))*.7+.3*g
    def side(q,sign):
        s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
        if np.any(np.diff(s)<=0):raise ValueError('Repeated section node')
        b=np.stack([np.interp(u*s[-1],s,x) for x in q.T],axis=1)
        # Radial directions rotate from upstream to transverse. Avoid a collapsed wake cut.
        theta=np.pi/2*(1-np.exp(-5*g))/(1-np.exp(-5))
        d=np.stack([-np.cos(theta),sign*np.sin(theta)],axis=1)
        d[-1]=[0,sign];d[0]=[-1,0]
        lo,hi=1.,2.
        for _ in range(64):
            r=(lo+hi)/2
            if first*sum(r**i for i in range(ny))<radius:lo=r
            else:hi=r
        h=np.r_[0,np.cumsum(first*lo**np.arange(ny))]
        if abs(h[-1]-radius)>1e-7*radius:raise ValueError('Layer budget infeasible')
        inner=b[None,:,:]+h[:,None,None]*d
        # Spread the outer grid along the wake while preserving the wall.
        inner[:,:,0]+=h[:,None]*g[None,:]*.45
        nw=n;dx=np.linspace(0,1,nw+1)[1:]
        # Match radial growth at the wake exit while leaving wake cut coincident.
        mix=(h/radius)[:,None]
        near=.03*dx+.97*dx**2
        extra=np.empty((ny+1,nw,2))
        extra[:,:,0]=inner[:,-1:,0]+wake_length*((1-mix)*near+mix*dx)
        extra[:,:,1]=inner[:,-1:,1]
        if radius>5*chord:
            extra[:,:,1]+=sign*.09*wake_length*near*(1-np.exp(-h[:,None]/(.045*chord)))
        return np.concatenate([inner,extra],axis=1)
    top=side(halves[0],1);bottom=side(halves[1],-1)
    P=np.concatenate([top[:,::-1],bottom[:,1:]],axis=1)
    for a,b,c in [(0,1,3),(1,2,0),(2,3,1),(3,0,2)]:
        q=[P[:-1,:-1],P[:-1,1:],P[1:,1:],P[1:,:-1]]
        v=q[b]-q[a];w=q[c]-q[a];jac=v[...,0]*w[...,1]-v[...,1]*w[...,0]
        if not np.all(jac<0):raise ValueError('Folded C-grid corner '+str((a,float(jac.max()))))
    return P,{((0,i),(0,i+1)) for i in range(n,3*n)}

def rudder(case,n):
    from external26 import mesh,patch
    a,z=section(case/'constant/triSurface/part_rudder.stl');c=np.ptp(a[:,0])
    P,w=cgrid(a,n,n//2,.004*c,1.5*c,3*c)
    count=mesh(case,P,w,True)
    if count.get('wall')!=2*n:raise ValueError('Unmatched wake')
    (case/'rudder28.json').write_text(json.dumps(dict(sectionZ=z,chord=c,faces=count,panels=n,scope='isolated midspan section; no tip or junction forces',production=False)))
if __name__=='__main__':rudder(Path(sys.argv[1]),int(sys.argv[2]))
