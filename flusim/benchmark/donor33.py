"""Geometric containment for fringe centres before native overset hole cutting."""
import numpy as np
from scipy.spatial import cKDTree
from gate32 import require
import hull33

UNIT=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]])
SIGN=2*UNIT-1

def shape(a):
    s=(1-UNIT)+SIGN*a[:,None,:]
    w=np.prod(s,axis=2)
    grad=SIGN*s[:,:,[1,2,0]]*s[:,:,[2,0,1]]
    return w,grad

def inside(vertices,points):
    """Invert the trilinear map. Never accept the nearest centre alone."""
    a=np.full(points.shape,.5,dtype=float)
    for _ in range(9):
        w,grad=shape(a)
        delta=np.einsum('ij,ijk->ik',w,vertices)-points
        J=vertices.transpose(0,2,1)@grad
        valid=np.linalg.det(J)>1e-24
        if np.all(np.linalg.norm(delta,axis=1)<1e-11):break
        a[valid]-=np.linalg.solve(J[valid],delta[valid,:,None])[:,:,0]
        np.clip(a,-.25,1.25,out=a)
    w,grad=shape(a)
    err=np.max(abs(np.einsum('ij,ijk->ik',w,vertices)-points),axis=1)
    return (err<1e-10)&(w.min(1)>=-1e-9)&(a.min(1)>=-1e-9)&(a.max(1)<=1+1e-9)&(np.linalg.det(vertices.transpose(0,2,1)@grad)>0),err

def locate(verts,targets):
    lo=verts.min(1);hi=verts.max(1)
    tree=cKDTree(verts.mean(1))
    hits=np.full(len(targets),-1,dtype=int);err=np.full(len(targets),np.inf)
    for n in (12,96):
        todo=np.flatnonzero(hits<0)
        if not len(todo):break
        idx=tree.query(targets[todo],k=min(n,len(verts)))[1].reshape(len(todo),-1)
        p=targets[todo,None,:]
        r,c=np.nonzero(((p>=lo[idx]-1e-10)&(p<=hi[idx]+1e-10)).all(axis=2))
        if not len(r):continue
        cell=idx[r,c];dest=todo[r]
        ok,error=inside(verts[cell],targets[dest])
        # A centre on a shared face may have two valid geometric choices.
        _,first=np.unique(dest[ok],return_index=True);which=np.flatnonzero(ok)[first]
        hits[dest[which]]=cell[which];err[dest[which]]=error[which]
    # Highly anisotropic cells may contain a point even if their centre
    # is outside the nearest 96. Exhaust all boxes for the unresolved set.
    # Do not accept a mere box hit or an unverified optimisation residual.
    from scipy.optimize import least_squares
    for k in np.flatnonzero(hits<0):
        target=targets[k]
        ids=np.flatnonzero(((target>=lo-1e-10)&(target<=hi+1e-10)).all(axis=1))
        if not len(ids):continue
        good,errors=inside(verts[ids],np.broadcast_to(target,(len(ids),3)))
        if good.any():
            j=np.flatnonzero(good)[0]
            hits[k]=ids[j];err[k]=errors[j]
            continue
        for i in ids:
            def residual(a):return shape(a[None])[0][0]@verts[i]-target
            fit=least_squares(residual,np.full(3,.5),bounds=(0.,1.),ftol=1e-14,xtol=1e-14,gtol=1e-14)
            jac=verts[i].T@shape(fit.x[None])[1][0]
            if fit.success and abs(fit.fun).max()<1e-10 and np.linalg.det(jac)>0:
                hits[k]=i;err[k]=abs(fit.fun).max();break
    return hits,err

def assess(blocks):
    x,f,_=blocks['hull'];p=x.reshape(-1,3)
    from bridge33 import centre
    points={};sizes={};cells={};offsets={};nr=x.shape[1]-1
    for name,(y,g,_) in blocks.items():
        if name=='hull':continue
        z=np.concatenate([y[g,-2],y[g,-1]],axis=1)
        points[name]=centre(z)
        offsets[name]=float(np.linalg.norm(points[name]-z.mean(1),axis=1).max())
        sizes[name]=np.ptp(z,axis=1)
        cells[name]=[]
    bounds={n:(a.min(0),a.max(0)) for n,a in points.items()}
    for h in hull33.slabs(x,f):
        v=p[h];lo=v.min(1);hi=v.max(1)
        for name,(a,b) in bounds.items():
            ok=((hi>=a)&(lo<=b)).all(axis=1)
            if ok.any():cells[name].append(h[ok])
    out={}
    for name,t in points.items():
        require(cells[name],'No geometric overlap for '+name)
        h=np.vstack(cells[name]);v=p[h]
        ids,err=locate(v,t);ok=ids>=0
        require(ok.any(),'No contained fringe centres for '+name)
        scale=np.linalg.norm(np.ptp(v[ids[ok]],axis=1),axis=1)/np.linalg.norm(sizes[name][ok],axis=1)
        out[name]=dict(maxVertexMeanOffsetM=offsets[name],centres=len(t),contained=int(ok.sum()),missing=int((~ok).sum()),
                       firstMissing=t[~ok][:8].tolist(),maxMapResidualM=float(err[ok].max()),
                       distinctBackgroundCells=int(len(np.unique(ids[ok]))),
                       minBackgroundLayer=int((h[ids[ok],0]%(nr+1)).min()),
                       bboxDiagonalRatioP05MedianP95=np.quantile(scale,[.05,.50,.95]).tolist())
    return dict(surfaces=out,complete=all(r['missing']==0 for r in out.values()),
                scope='Pre-cut geometric candidates at polyhedral volume centroids only. No donor weights, stencil, swept motion or conservation test.',
                nativeStencilVerified=False)

