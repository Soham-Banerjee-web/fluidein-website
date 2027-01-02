"""Closed body-fitted six-sector O-grid; isolated hull topology pilot only."""
import json,sys
from pathlib import Path
import numpy as np
import surface20 as s
from conforming20 import msh

def generate(case,n=24,nr=18):
    p,f,_=s.read(case/'constant/triSurface/hull.stl')
    p=np.asarray(p); tri=p[np.asarray(f)]
    low=p.min(0);high=p.max(0);center=(low+high)/2;scale=(high-low)/2
    if not s.inside(tuple(center),p.tolist(),f):raise ValueError('Hull not star-shaped about bounding center')
    a=tri[:,0]-center; e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0]
    pts={};elem=[];nodes={};radii=[];cache={}
    def node(key,k):
        token=(key,k)
        if token in nodes:return nodes[token]
        d=np.asarray(key,float)/n*scale
        if key not in cache:
            h=np.cross(d,e2);det=np.einsum('ij,ij->i',e1,h); ok=np.abs(det)>1e-16
            inv=np.zeros_like(det);inv[ok]=1/det[ok]
            u=np.einsum('ij,ij->i',-a,h)*inv;q=np.cross(-a,e1)
            v=q@d*inv;t=np.einsum('ij,ij->i',e2,q)*inv
            hit=np.sort(t[ok&(u>=-1e-9)&(v>=-1e-9)&(u+v<=1+1e-9)&(t>0)])
            if not len(hit) or hit[-1]-hit[0]>1e-6:raise ValueError('Non-star-shaped hull ray')
            wall=hit[0]
            cache[key]=wall
        wall=cache[key]
        if k==0:radii.append(float(wall))
        # smooth radial expansion; outer boundary is a scaled cubed surface
        alpha=(k/nr)**1.45; x=center+d*(wall+(4-wall)*alpha)
        i=len(pts)+1;nodes[token]=i;pts[i]=tuple(x);return i
    for dim in range(3):
        u,v=(dim+1)%3,(dim+2)%3
        for side in (-n,n):
            def key(i,j):
                a=[0]*3;a[dim]=side;a[u]=-n+2*i;a[v]=-n+2*j;return tuple(a)
            for i in range(n):
                for j in range(n):
                    corners=[key(i,j),key(i+1,j),key(i+1,j+1),key(i,j+1)]
                    if side<0:corners=corners[::-1]
                    for k in range(nr):
                        q=tuple(node(a,k) for a in corners)+tuple(node(a,k+1) for a in corners)
                        if s.volume(*(pts[q[m]] for m in (0,1,3,4)))<=0:raise ValueError('Inverted O-grid cell corner')
                        elem.append((5,100,q))
                        if k==0:elem.append((3,4,q[:4][::-1]))
                        if k==nr-1:elem.append((3,1 if dim==0 and side>0 else 2 if dim==0 else 3,q[4:]))
    msh(case/'alternative.msh',pts,elem,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull'),100:(3,'fluid')})
    meta=json.loads((case/'condition.json').read_text());meta['patches']=['hull'];(case/'condition.json').write_text(json.dumps(meta))
    (case/'structured20.json').write_text(json.dumps(dict(cells=6*n*n*nr,sectors=6,wallSamples=len(radii),radialIntersectionRange=[min(radii),max(radii)],scope='actual isolated hull sampled from STL; topology pilot; not full domain or geometric convergence'),indent=2))
if __name__=='__main__':generate(Path(sys.argv[1]))
