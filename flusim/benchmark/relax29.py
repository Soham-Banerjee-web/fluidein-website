"""Rotate interior face planes toward the centre-to-centre direction; protect boundary nodes."""
import numpy as np
import elliptic23 as e
def improve(points,elems):
    p=np.array(list(points.values()),float);h=np.array([v for t,m,v in elems if t==5])-1
    fixed=np.unique(np.array([v for t,m,v in elems if t==3]))-1
    pairs=e.face_pairs(h);f,i,j=pairs
    before=q=e.metrics(p,h,pairs)
    for step in range(30):
        if q['maxAngle']<61:break
        c=p[h].mean(1);d=c[j]-c[i];d/=np.linalg.norm(d,axis=1)[:,None]
        a=p[f];n=np.cross(a[:,2]-a[:,0],a[:,3]-a[:,1]);n/=np.linalg.norm(n,axis=1)[:,None]
        dot=np.sum(n*d,axis=1);ids=np.flatnonzero(abs(dot)<np.cos(np.deg2rad(max(57,q['maxAngle']-2))))
        if len(ids)==0:break
        n=n[ids]*np.sign(dot[ids,None]);d=d[ids];a=a[ids];v=a-a.mean(1)[:,None,:]
        # Blend face rotation with centroid displacement of the two adjacent cells.
        inc=-np.sum(v*d[:,None,:],axis=2)[:,:,None]*n[:,None,:]
        delta=np.zeros_like(p);weight=np.zeros(len(p))
        np.add.at(delta,f[ids],inc);np.add.at(weight,f[ids],1)
        tangent=d-n*np.sum(n*d,axis=1)[:,None]
        for k,sgn in [(i,1),(j,-1)]:
            ix=h[k[ids]]
            shift=sgn*.3*np.linalg.norm(c[j[ids]]-c[i[ids]],axis=1)[:,None]*tangent
            np.add.at(delta,ix,shift[:,None,:]);np.add.at(weight,ix,1)
        delta/=np.maximum(weight,1)[:,None];delta[fixed]=0
        for r in (.4,.2,.1,.05,.025):
            trial=p+delta*r
            cand=e.metrics(trial,h,pairs)
            if cand['maxAngle']<q['maxAngle'] and cand['above65']<=q['above65'] and e.positive(trial,h):
                p=trial;q=cand;break
        else:break
    # Local worst-face angle descent with a global quality check after each update.
    free=np.ones(len(p),bool);free[fixed]=False
    for _ in range(12):
        if q['maxAngle']<60:break
        c=p[h].mean(1);d=c[j]-c[i];A=p[f]
        normal=np.cross(A[:,2]-A[:,0],A[:,3]-A[:,1])
        cos=np.abs(np.sum(normal*d,axis=1))/(np.linalg.norm(normal,axis=1)*np.linalg.norm(d,axis=1))
        ids=np.flatnonzero(cos<np.cos(np.deg2rad(max(58,q['maxAngle']-1.5))))
        if not len(ids):break
        g=np.zeros_like(p)
        for k in ids:
            a,b=i[k],j[k];D=d[k];N=normal[k];u=N/np.linalg.norm(N);v=D/np.linalg.norm(D)
            scale=np.sign(u@v);gd=scale*(u-(u@v)*v)/np.linalg.norm(D)
            gn=scale*(v-(u@v)*u)/np.linalg.norm(N)
            ga=np.cross(A[k,3]-A[k,1],gn);gb=np.cross(gn,A[k,2]-A[k,0])
            nodes=np.union1d(h[a],h[b]);local=np.zeros((len(nodes),3))
            local[np.searchsorted(nodes,h[a])]-=gd/8;local[np.searchsorted(nodes,h[b])]+=gd/8
            local[np.searchsorted(nodes,f[k])]+=np.array([-ga,-gb,ga,gb])
            local[~free[nodes]]=0
            g[nodes]+=local*(np.cos(np.deg2rad(56))-cos[k])/max(np.sum(local**2),1e-18)
        for r in (.7,.35,.1,.025):
            trial=p+r*g;score=e.metrics(trial,h,pairs)
            if score['maxAngle']<q['maxAngle'] and score['above65']<=q['above65'] and e.positive(trial,h):
                p=trial;q=score;break
        else:break
    return {k+1:tuple(x) for k,x in enumerate(p)},dict(before=before,after=q)
