"""Weighted graph-Laplace elliptic relaxation on conforming structured blocks."""
import numpy as np
CORNERS=((0,1,3,4),(1,2,0,5),(2,3,1,6),(3,0,2,7),(4,7,5,0),(5,4,6,1),(6,5,7,2),(7,6,4,3))
FACES=((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7))
EDGES=((0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7))
def positive(p,h):
    q=p[h]
    return all(np.all(np.einsum('ij,ij->i',np.cross(q[:,j]-q[:,i],q[:,k]-q[:,i]),q[:,l]-q[:,i])>0) for i,j,k,l in CORNERS)
def face_pairs(h):
    f=np.concatenate([h[:,v] for v in FACES]);owners=np.tile(np.arange(len(h)),len(FACES))
    key=np.sort(f,axis=1);o=np.lexsort(key.T[::-1]);key=key[o];f=f[o];owners=owners[o]
    hit=np.flatnonzero(np.all(key[1:]==key[:-1],axis=1))
    if np.any(np.diff(hit)==1):raise ValueError('Nonmanifold structured face')
    return f[hit],owners[hit],owners[hit+1]
def metrics(p,h,pairs):
    f,a,b=pairs;v=p[f];n=np.cross(v[:,1]-v[:,0],v[:,2]-v[:,0])+np.cross(v[:,2]-v[:,0],v[:,3]-v[:,0])
    c=p[h].mean(axis=1);d=c[b]-c[a]
    cos=np.abs(np.einsum('ij,ij->i',n,d))/np.maximum(np.linalg.norm(n,axis=1)*np.linalg.norm(d,axis=1),1e-100)
    ang=np.degrees(np.arccos(np.clip(cos,0,1)))
    return dict(maxAngle=float(ang.max()),meanAngle=float(ang.mean()),above65=int((ang>65).sum()),above70=int((ang>70).sum()),p95=float(np.percentile(ang,95)))
def smooth(points,elements,iters=24):
    p=np.asarray([points[i] for i in range(1,len(points)+1)],float)
    h=np.asarray([v for t,m,v in elements if t==5],int)-1
    fixed=np.unique(np.asarray([v for t,m,v in elements if t==3],int))-1
    free=np.ones(len(p),bool);free[fixed]=False
    original=p.copy();pairs=face_pairs(h)
    e=np.sort(np.concatenate([h[:,v] for v in EDGES]),axis=1);e=np.unique(e,axis=0)
    a,b=e.T;w=1/np.maximum(np.linalg.norm(p[a]-p[b],axis=1),1e-10)**2
    denom=np.bincount(np.r_[a,b],weights=np.r_[w,w],minlength=len(p))
    before=metrics(p,h,pairs);current=before;accepted=0
    for _ in range(iters):
        accum=np.zeros_like(p)
        np.add.at(accum,a,p[b]*w[:,None]);np.add.at(accum,b,p[a]*w[:,None])
        target=accum/np.maximum(denom[:,None],1e-100);delta=target-p;delta[~free]=0
        for alpha in (.5,.25,.125,.0625):
            c=p+alpha*delta
            if not positive(c,h):continue
            q=metrics(c,h,pairs)
            # Do not trade the worst face angle for a lower average.
            if q['maxAngle']<=current['maxAngle']+1e-9 and q['above65']<=current['above65'] and q['meanAngle']<current['meanAngle']-1e-7:
                p=c;current=q;accepted+=1;break
        else:break
    if not np.array_equal(p[fixed],original[fixed]) or not positive(p,h):raise ValueError('Elliptic relaxation violated boundary/Jacobian')
    return {i+1:tuple(v) for i,v in enumerate(p)},dict(before=before,after=current,acceptedIterations=accepted,fixedNodes=len(fixed),scope='weighted discrete Laplace relaxation; centroid-based quality proxy; OpenFOAM authoritative')
