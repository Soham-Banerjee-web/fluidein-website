"""Closed body-fitted six-sector O-grid; isolated hull topology pilot only."""
import json,sys
from pathlib import Path
import numpy as np
import surface20 as s
from conforming20 import msh

def generate_trial(case,n=24,nr=18,strength=.2,name='hull',theta=1.28,blend=1.,span=True):
    p,f,_=s.read(case/'constant/triSurface'/(name+'.stl'))
    vn=np.asarray(s.normals(p,f)); p=np.asarray(p); tri=p[np.asarray(f)]
    low=p.min(0);high=p.max(0);center=(low+high)/2;scale=(high-low)/2
    if not s.inside(tuple(center),p.tolist(),f):raise ValueError('Hull not star-shaped about bounding center')
    a=tri[:,0]-center; e1=tri[:,1]-tri[:,0];e2=tri[:,2]-tri[:,0]
    pts={};elem=[];nodes={};radii=[];cache={}
    def node(key,k):
        token=(key,k)
        if token in nodes:return nodes[token]
        unit=np.asarray(key,float)/n
        # Spherified cross-section and tip-biased polar spacing on the long axis.
        u,v,w=unit
        d=np.asarray([np.sin(theta*u), v*np.sqrt(1-.36*w*w)*np.cos(theta*u), w*np.sqrt(1-.36*v*v)*np.cos(theta*u)])*scale
        if span and scale.argmax()==1:d=np.roll(d/scale,1)*scale
        if key not in cache:
            h=np.cross(d,e2);det=np.einsum('ij,ij->i',e1,h); ok=np.abs(det)>1e-16
            inv=np.zeros_like(det);inv[ok]=1/det[ok]
            u=np.einsum('ij,ij->i',-a,h)*inv;q=np.cross(-a,e1)
            v=q@d*inv;t=np.einsum('ij,ij->i',e2,q)*inv
            valid=np.flatnonzero(ok&(u>=-1e-9)&(v>=-1e-9)&(u+v<=1+1e-9)&(t>0));hit=np.sort(t[valid])
            if not len(hit) or hit[-1]-hit[0]>1e-6:raise ValueError('Non-star-shaped hull ray')
            wall=hit[0]
            j=valid[np.argmin(t[valid])]; aa,bb,cc=f[j]
            normal=(1-u[j]-v[j])*vn[aa]+u[j]*vn[bb]+v[j]*vn[cc];normal/=np.linalg.norm(normal)
            if blend<1.:
                axis=d/scale**2;axis/=np.linalg.norm(axis)
                normal=blend*normal+(1-blend)*axis;normal/=np.linalg.norm(normal)
            cache[key]=(wall,normal)
        wall,normal=cache[key]
        if k==0:radii.append(float(wall))
        # Constant normal distance creates a near-body shell. It cannot serve as the complete exterior domain.
        alpha=(k/nr)**(1. if name in ('part_rudder','part_elevator') else 1.15)
        x=center+d*wall+alpha*strength*min(scale)*normal
        i=len(pts)+1;nodes[token]=i;pts[i]=tuple(x);return i
    if name=='part_elevator':
        # Local area-weighted normals of the sampled surface itself, including tip seams.
        normals={}
        for dim in range(3):
            ax,bx=(dim+1)%3,(dim+2)%3
            for side in (-n,n):
                def facekey(i,j):
                    z=[0]*3;z[dim]=side;z[ax]=2*i-n;z[bx]=2*j-n;return tuple(z)
                for i in range(n):
                    for j in range(n):
                        keys=[facekey(i,j),facekey(i+1,j),facekey(i+1,j+1),facekey(i,j+1)]
                        verts=np.array([pts[node(t,0)] for t in keys])
                        for m,t in enumerate(keys):
                            v=np.cross(verts[(m+1)%4]-verts[m],verts[m-1]-verts[m])*np.sign(side)
                            normals[t]=normals.get(t,0)+v/np.linalg.norm(v)
        for t,v in normals.items():cache[t]=(cache[t][0],v/np.linalg.norm(v))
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
    # Independent all-corner Jacobian guard for trilinear hex cells.
    a=np.asarray([pts[i] for i in range(1,len(pts)+1)])
    hexa=a[np.asarray([v for t,m,v in elem if t==5])-1]
    for i,j,k,l in [(0,1,3,4),(1,2,0,5),(2,3,1,6),(3,0,2,7),(4,7,5,0),(5,4,6,1),(6,5,7,2),(7,6,4,3)]:
        v=np.einsum('ij,ij->i',np.cross(hexa[:,j]-hexa[:,i],hexa[:,k]-hexa[:,i]),hexa[:,l]-hexa[:,i])
        if np.any(v<=0):raise ValueError('Inverted O-grid corner Jacobian')
    import elliptic23
    pts,q=elliptic23.smooth(pts,elem,iters=3)
    if name!='hull':
        import relax29
        pts,q['relaxation']=relax29.improve(pts,elem)
    from gap29 import audit
    q['volumeCheck']=audit(pts,elem)
    if q['volumeCheck']['invalid']:raise ValueError('Inverted O-grid interior')
    (case/'elliptic23.json').write_text(json.dumps(q,indent=2))
    import probe30
    (case/'shell30.json').write_text(json.dumps(probe30.score(pts,elem),indent=2))
    msh(case/'alternative.msh',pts,elem,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,name),100:(3,'fluid')})
    meta=json.loads((case/'condition.json').read_text());meta['patches']=[name];(case/'condition.json').write_text(json.dumps(meta))
    (case/'structured20.json').write_text(json.dumps(dict(cells=6*n*n*nr,sectors=6,wallSamples=len(radii),radialIntersectionRange=[min(radii),max(radii)],shellThicknessM=float(strength*min(scale)),scope='elliptic-relaxed isolated component O-grid pilot; not full domain or geometric convergence'),indent=2))
def generate(case,n=24,nr=18,name='hull'):
    rejected=[]
    first=json.loads((case/'condition.json').read_text())['mesh']['wallPlan13']['patches'][name]
    gap=first.get('minimumGapM');p=np.asarray(s.read(case/'constant/triSurface'/(name+'.stl'))[0]);scale=np.ptp(p,axis=0).min()/2
    cap=min(.8,.4*gap/scale) if gap and name!='hull' else .8
    for strength in (cap,cap*.75,cap*.5,cap*.25,cap*.125):
        try:
            generate_trial(case,n,nr,strength,name)
            p=case/'structured20.json';q=json.loads(p.read_text());q['rejectedStrengths']=rejected;p.write_text(json.dumps(q,indent=2))
            return
        except ValueError as e:
            if 'Inverted O-grid' not in str(e):raise
            rejected.append(strength)
    raise ValueError('All normal-guided candidates inverted')
if __name__=='__main__':generate(Path(sys.argv[1]))


