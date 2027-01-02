"""Local surface fitting at the Adaptive33 elevator discrepancy. No STL edits."""
import numpy as np
from scipy.optimize import root
from gate32 import require
import gap29

WITNESS=np.array([-0.7446318587971479, -0.046848679126845046, -0.16753520550065742])
CENTRE=np.array([-.82,0.,-.18])
def upper(source,xy):
    return gap29.hit(source,'part_elevator',CENTRE,np.eye(3),xy-CENTRE[:2],1)+CENTRE[2]

def height(vertices,xy):
    def point(a):
        u,v=a
        return np.array([(1-u)*(1-v),u*(1-v),u*v,(1-u)*v])@vertices
    fit=root(lambda a:point(a)[:2]-xy,[.5,.5])
    require(np.max(abs(fit.fun))<1e-10 and np.all((fit.x>=0)&(fit.x<=1)),'Witness left its wall face')
    return point(fit.x)[2]

def fit(source,x,f):
    target=upper(source,WITNESS[None,:2])[0]
    q=f[1014]
    fixed=x[q,0]
    old=height(fixed,WITNESS[:2])
    require(abs(old-target)<.0001,'Unsupported elevator')
    # Move a small surface neighbourhood along the chord. Re-intersect each
    # moved node with the source triangles. The external collar stays fixed.
    w=x[:,0]
    low,high=fixed.min(0),fixed.max(0)
    dist=np.maximum(np.maximum(low-w,w-high),0.)
    radius=np.linalg.norm(dist/np.array([.027,.078,.004]),axis=1)
    ids=np.flatnonzero(radius<1.)
    r=radius[ids]
    taper=1.-r*r*(3.-2.*r)
    require(w[ids,2].min()>CENTRE[2],'Elevator patch too wide')
    moved=w[ids].copy()
    moved[:,0]-=.002*taper
    moved[:,2]=upper(source,moved[:,:2])
    shift=moved-w[ids]
    y=x.copy()
    y[ids]+=shift[:,None,:]*(1.-np.arange(x.shape[1])/(x.shape[1]-1))[None,:,None]
    z=height(y[q,0],WITNESS[:2])
    meta=dict(stlZ=float(target),originalZ=float(old),fittedZ=float(z),
              maxNodeDisplacement=float(np.linalg.norm(shift,axis=1).max()),residualM=float(z-target),
              verticesMoved=len(ids),nodeIds=q.tolist())
    require(abs(z-target)<1.e-6 and z<WITNESS[2] and abs(upper(source,moved[:,:2])-moved[:,2]).max()<1.e-9,'Wall fit failed')
    import patch34
    return patch34.register(source,x,y,f,q,meta)
