"""Closed six-block hull O-grid extending to a graded far field. Survey benchmark only."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import surface20
from gate32 import require

def project(tri,dirs):
    # A ray hits a triangle when the three local coefficients are nonnegative.
    # All normals must face out from the origin for this closed star-shaped hull.
    a,b,c=tri.transpose(1,0,2)
    require((np.einsum('ij,ij->i',np.cross(b-a,c-a),a)>0).all(),'Hull is not star shaped')
    inv=np.linalg.inv(tri)
    def unit(v):return v/np.linalg.norm(v,axis=1)[:,None]
    tree=cKDTree(unit(tri.mean(1)))
    depths=np.zeros(len(dirs))
    for count in (18,90,400):
        left=np.flatnonzero(depths==0)
        if not len(left):break
        for i in range(0,len(left),1200):
            sel=left[i:i+1200]
            ids=tree.query(unit(dirs[sel]),k=min(len(tri),count))[1]
            weights=np.einsum('bi,bkij->bkj',dirs[sel],inv[ids])
            den=np.where(weights.min(axis=2)>=-1e-9,weights.sum(axis=2),0.)
            depths[sel]=den.max(axis=1)
    require((depths>0).all(),'Surface projection failed')
    return dirs/depths[:,None]

def ring_grid(n,nx):
    # Index vertices on the boundary of a topological brick. One shared
    # vertex per seam, four longitudinal faces and two end caps.
    vertices={};quads=[]
    def node(v):
        return vertices.setdefault(tuple(v),len(vertices))
    sizes=(nx,n,n)
    for d in range(3):
        a=(d+1)%3;b=(d+2)%3
        for face in (0,sizes[d]):
            for i in range(sizes[a]):
                for j in range(sizes[b]):
                    corner=[]
                    for k,l in ((0,0),(1,0),(1,1),(0,1)):
                        v=[0,0,0];v[d]=face;v[a]=i+k;v[b]=j+l;corner.append(node(v))
                    quads.append(corner if face else corner[::-1])
    return np.array(list(vertices)),np.array(quads,dtype=np.int32)

def heights(n,first,total):
    require(n*first<total,'Excessive near-wall thickness')
    lo,hi=1.,2.
    for _ in range(50):
        r=.5*(lo+hi)
        if first*(r**np.arange(n)).sum()<total:lo=r
        else:hi=r
    h=np.r_[0.,np.cumsum(first*lo**np.arange(n))]
    require(abs(h[-1]-total)<1e-8 and lo<=1.20,'Radial progression exceeds design limits')
    return h

def generate(case,n=24,nr=64,axial=1.,focus=.35,first=.00107):
    p,t,_=surface20.read(case/'constant/triSurface/hull.stl')
    tri=np.array(p)[np.array(t)]
    # Parameters set longitudinal resolution and outlet grading, not wall position.
    # The surface coordinates are obtained by intersecting the actual triangles.
    knot=np.array([0,.23,.49,.77,1.05,1.29,np.pi/2, np.pi/2+1.04, np.pi/2+1.04+.55, np.pi+1.04-.23,np.pi+1.04])
    div=np.array([14,17,37,21,14,15,76,19,30,13])
    div=np.rint(div*axial).astype(int)
    nx=int(div[1:-1].sum())
    vertices,f=ring_grid(n,nx)
    i,j,k=vertices.T
    u,v=j*2./n-1,k*2./n-1
    R=np.hypot(u,v)
    # Angle and position vary continuously through every seam.
    s=np.interp(i,np.cumsum(np.r_[0,div[1:-1]]),knot[1:-1])
    s+=.23*(R-1)*(np.exp(-i/float(div[0]))-np.exp(-(nx-i)/float(div[-1])))
    s[i==0]=.23*R[i==0];s[i==nx]=np.pi+1.04-.23*R[i==nx]
    phi=np.arctan2(v,u)
    if isinstance(focus,tuple):
        # Concentrate cells across the aileron thickness without coarsening
        # the rudder and elevator donor band. The support is fixed in s.
        ufocus=np.clip((s-1.15)/.31,0,1)*np.clip((2.36-s)/.50,0,1)
        focus=focus[0]+(focus[1]-focus[0])*ufocus**2*(3-2*ufocus)
    phi-=focus*.25*np.sin(4*phi)*np.minimum(1,i/22)*np.minimum(1,(nx-i)/22)
    y,z=np.cos(phi),np.sin(phi)
    a=np.clip(s,0,np.pi/2);b=np.clip(s-np.pi/2-1.04,0,np.pi/2)
    mid=np.clip(s-np.pi/2,0,1.04)
    x=-.29-.86*np.cos(a)+mid+.40*np.sin(b)
    r=.16*np.sin(a)*np.cos(b)
    directions=np.c_[x,r*y,r*z]
    wall=project(tri,directions)
    require(np.max(np.linalg.norm(wall-directions,axis=1))<.03,'Outside survey shape envelope')
    # Smoothly turn the extrusion toward the far field to limit grazing angles.
    theta=np.interp(s,knot,np.pi*np.array([0,.062,.133,.185,.25,.305,.37,.686,.788,.946,1.]))
    c=np.cos(theta);st=np.sin(theta)
    ray=np.c_[-c,st*y,st*z]
    D=5.4
    h=heights(nr,first,D)
    offset=h[None,:]*(1+1.56*np.maximum(c[:,None],0.)**3*(h[None,:]/D)**.72)
    # Correct the projected wall distance where an extrusion ray is oblique.
    # Blend the correction out before the far field. Never displace a wall node.
    dx=np.where(s<np.pi/2,.86*np.sin(a),np.where(s>np.pi/2+1.04,.40*np.cos(b),1.))
    dr=.16*(np.cos(a)-np.sin(b))
    cosine=(c*dr+st*dx)/np.hypot(dx,dr)
    require(cosine.min()>.5,'Grazing extrusion')
    offset+=h[None,:]*(1/cosine[:,None]-1)*np.exp(-h[None,:]/.025)
    require((np.diff(offset,axis=1)>0).all(),'Folded projection correction')
    # Restore wider angular spacing downstream without making the near-cap
    # extrusion more oblique. The same end planes are retained at both levels.
    far=np.interp(s,knot,np.pi*np.array([0,.05,.114,.177,.25,.305,.37,.686,.788,.946,1.]))
    farRay=np.c_[-np.cos(far),np.sin(far)*y,np.sin(far)*z]
    blend=(1-np.exp(-h/.08))[None,:,None]
    coords=wall[:,None,:]+offset[:,:,None]*(ray[:,None,:]+(farRay-ray)[:,None,:]*blend)
    area=np.cross(wall[f[:,2]]-wall[f[:,0]],wall[f[:,3]]-wall[f[:,1]])*.5
    vol=np.einsum('ij,ij->i',area,wall[f].mean(axis=1)).sum()/3
    stl=np.einsum('ij,ij->i',np.cross(tri[:,1],tri[:,2]),tri[:,0]).sum()/6
    ratio=abs(vol/stl-1)
    require(ratio<.02,'Excessive volume shift')
    firstProjected=np.einsum('ij,ij->i',area,(coords[:,1]-wall)[f].mean(1))/np.linalg.norm(area,axis=1)
    require(firstProjected.min()>0,'Inverted first layer')
    report=dict(panels=n,axialIntervals=nx,wallFaces=len(f),radialLayers=nr,cells=len(f)*nr,volumeChangeFraction=float(ratio),
                firstNormalMm=(np.quantile(firstProjected,[0,.05,.5,.95,1])*1000).tolist(),growth=float(h[2]/h[1]-1),
                extent=[coords[:,-1].min(0).tolist(),coords[:,-1].max(0).tolist()])
    return coords,f,report

def slabs(coords,f,levels=None):
    nr=coords.shape[1]-1
    for j in range(0,len(f),2000):
        base=f[j:j+2000,None,:]*(nr+1)+np.arange(nr if levels is None else levels,dtype=np.int32)[None,:,None]
        yield np.concatenate([base,base+1],axis=-1).reshape(-1,8)

