"""Fit the neighbourhood around the elevator defect to the unmodified source triangles."""
import numpy as np
from scipy.optimize import least_squares
from gate32 import require
import surface20
from elevator34 import CENTRE,WITNESS

def projectors(source):
    # Top half of the manufactured foil is a height field in the local chord/span frame.
    p,t,_=surface20.read(source/'constant/triSurface/part_elevator.stl')
    tri=np.asarray(p)[np.array(t)]
    normals=np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0])
    tri=tri[normals[:,2]>1.e-13]
    tri=tri[((tri.max(1)>[-.81,-.185,-.18])&(tri.min(1)<[-.69,.05,0])).all(1)]
    inv=np.linalg.inv(np.concatenate([tri[:,:,:2],np.ones((len(tri),3,1))],axis=-1))
    plane=(inv@tri[:,:,2,None])[:,:,0]
    def z(q):
        xy=np.c_[q,np.ones(len(q))]
        # Barycentric containment, no nearest-triangle extrapolation.
        a=(xy@inv.reshape(len(inv),3,3).transpose(1,0,2).reshape(3,-1)).reshape(len(q),-1,3)
        r=a.min(-1)
        require(np.all(r.max(1)>-1.e-8),'Elevator sample outside source surface')
        lines=plane[np.argmax(r,axis=1)]
        return (xy*lines).sum(axis=1),lines[:,:2]
    return z

def register(source,x,y,f,quad,meta):
    moved=np.flatnonzero((x[:,0]!=y[:,0]).any(axis=1))
    faces=f[np.isin(f,moved).any(1)]
    nodes,local=np.unique(faces,return_inverse=True)
    local=local.reshape(-1,4)
    free=np.flatnonzero(np.isin(nodes,np.setdiff1d(moved,quad)))
    project=projectors(source)
    def samples(n):
        a,b=np.meshgrid((np.arange(n)+.5)/n,(np.arange(n)+.5)/n)
        u=np.stack([(1-a)*(1-b),a*(1-b),a*b,(1-a)*b],axis=-1).reshape(-1,4)
        w=np.zeros((len(local),len(u),len(nodes)))
        for i,node in enumerate(local):w[i][:,node]=u
        return w.reshape(-1,len(nodes))
    ref=x[nodes,0];base=y[nodes,0]
    w=samples(5)
    def fit(a):
        v=base.copy()
        v[free,:2]=ref[free,:2]+a.reshape(-1,2)*.001
        v[free,2],slope=project(v[free,:2])
        r=w@v
        exact,b=project(r[:,:2])
        res=(r[:,2]-exact)*1.e6
        jac=(w[:,free,None]*(slope[None]-b[:,None])*1000.).reshape(len(r),-1)
        return v,np.r_[res,a*55.],np.vstack([jac,np.eye(len(a))*55.])
    init=((base[free,:2]-ref[free,:2])*1000).ravel()
    result=least_squares(lambda a:fit(a)[1],init,jac=lambda a:fit(a)[2],bounds=(-2.1,2.1),max_nfev=35)
    aligned=fit(result.x)[0]
    restored=y.copy()
    restored[nodes]+=(aligned-base)[:,None,:]*(1.-np.arange(x.shape[1])/(x.shape[1]-1))[None,:,None]
    check=samples(9)
    def metrics(v):
        q=check@v
        drift=abs(q[:,2]-project(q[:,:2])[0])
        return dict(rmsM=float(np.sqrt(np.mean(drift**2))),meanM=float(drift.mean()),maxM=float(drift.max()))
    before,after=metrics(ref),metrics(aligned)
    meta.update(facesChecked=len(local),checkPoints=len(check),patchBefore=before,patchAfter=after,
                maxNodeDisplacement=float(np.linalg.norm(aligned-ref,axis=1).max()))
    require(after['rmsM']<before['rmsM'] and after['meanM']<before['meanM'],'Elevator fit degraded')
    return restored,meta
