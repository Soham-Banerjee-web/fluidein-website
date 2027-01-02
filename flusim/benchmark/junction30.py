"""Two closed, star-shaped STL components with one conforming block interface."""
import numpy as np,json,sys
from pathlib import Path
import surface20,elliptic23
from conforming20 import msh
def rays(path,ratio):
    p,f,_=surface20.read(path);p=np.array(p);tri=p[np.array(f)]
    center=(p.min(0)+p.max(0))/2
    mid=center.copy();axes=np.ptp(p,axis=0)*.5
    b=tri[:,1]-tri[:,0];c=tri[:,2]-tri[:,0];
    def hit(point):

        center=mid+np.clip((point-mid)/axes,-1.,1.)*axes*(1-(min(axes)/axes)**2)*ratio
        if np.linalg.norm((center-mid)/axes)>.95:center=mid+(center-mid)*.95/np.linalg.norm((center-mid)/axes)
        a=tri[:,0]-center;q=np.cross(-a,b);num=np.sum(c*q,axis=1)
        d=point-center;h=np.cross(d,c);det=np.sum(b*h,axis=1);inv=np.divide(1.,det,out=np.zeros_like(det),where=abs(det)>1e-18)
        u=np.sum(-a*h,axis=1)*inv;v=(q@d)*inv;t=num*inv
        x=t[(u>=-1e-8)&(v>=-1e-8)&(u+v<=1+1e-8)&(t>0)]
        if not len(x) or np.ptp(x)>1e-6 or max(x)>=1:raise ValueError('Non-star or insufficient block clearance')
        return center+d*x.min()
    return hit
def trial(case,n,ratio=.75,reach=7,depth=3,grading=1.,bias=0.,bodyRatio=.91):
    from gap29 import geometry,audit as screen
    o,B,gap=geometry(case);normal=B[2]
    base=case/'constant/triSurface'
    hp=np.asarray(surface20.read(base/'hull.stl')[0])
    rp=np.asarray(surface20.read(base/'part_rudder.stl')[0])
    xmin,xmax=rp[:,0].min()-4*gap,rp[:,0].max()+4*gap
    width=max(abs(rp[:,1]))+2*gap
    ceiling=hp[:,2].max()+4*gap
    top=rp[:,2].max()+4*gap
    lower=hp[:,2].min()-6*gap
    nr=depth
    pts={};elems=[];shared={};links={};samples={}
    # The common separator follows stern taper. Exact same nodes are used by both blocks.
    def sep(x,y):
        plane=o[2]-((x-o[0])*normal[0]+(y-o[1])*normal[1])/normal[2]
        return min(ceiling,plane)
    if min(sep(x,y)-z for x,y,z in hp)<=0 or min(z-sep(x,y) for x,y,z in rp)<=0:
        raise ValueError('Separating surface crosses geometry')
    def line(b,c):
        t=np.linspace(0,1,n+1)
        return b+(c-b)*((1-bias)*t+bias*.5*(1-np.cos(np.pi*t)))
    def axis(a,b,c,d,m):return np.r_[np.linspace(a,b,m+1)[:-1],line(b,c),np.linspace(c,d,m+1)[1:]]
    def block(tag,name,X,Y,Z):
        hit=rays(case/'constant/triSurface'/(name+'.stl'),ratio if tag==5 else bodyRatio);cache={};size=[len(v)-1 for v in (X,Y,Z)]
        def node(key,k):
            if key not in cache:
                i,j,l=key;x=X[i];y=Y[j];z=Z[l];plane=sep(x,y)
                outer=np.array([x,y,(lower+(plane-lower)*z) if tag==4 else plane+(top-plane)*z])
                wall=hit(outer);ids=[]
                for r in range(nr+1):
                    point=wall+(outer-wall)*(r/nr)**grading
                    token=(round(x,12),round(y,12))
                    joint=(r==nr and ((tag==4 and l==size[2] and xmin-1e-10<x<xmax+1e-10 and abs(y)<width+1e-10) or (tag==5 and l==0)))
                    if joint and tag==5:
                        idx=shared[token]
                        if np.linalg.norm(pts[idx]-point)>1e-12:raise ValueError('Joint coordinate mismatch')
                    else:
                        idx=len(pts)+1;pts[idx]=point
                        if joint:shared[token]=idx
                    ids.append(idx)
                cache[key]=ids
            return cache[key][k]
        for dim in range(3):
            u,v=(dim+1)%3,(dim+2)%3
            for side in [0,size[dim]]:
                for i in range(size[u]):
                    for j in range(size[v]):
                        def key(a,b):
                            t=[0]*3;t[dim]=side;t[u]=a;t[v]=b;return tuple(t)
                        face=[key(i,j),key(i+1,j),key(i+1,j+1),key(i,j+1)]
                        if not side:face.reverse()
                        ids=[tuple(node(a,k) for a in face) for k in range(nr+1)]
                        elems.append((3,tag,ids[0][::-1]))
                        for a,b in zip(ids,ids[1:]):elems.append((5,100,a+b))
                        if dim==2 and set(ids[-1])<=joint_ids(shared,ids[-1]):
                            links.setdefault(tuple(sorted(ids[-1])),[]).append(tag)
                        else:elems.append((3,1 if dim==0 and side else 2 if dim==0 else 3,ids[-1]))
        samples[name]=len(cache)
    def joint_ids(shared,face):return set(shared.values())
    x=axis(hp[:,0].min()-reach*gap,xmin,xmax,hp[:,0].max()+reach*gap,2*n);y=axis(-ceiling,-width,width,ceiling,n)
    block(4,'hull',x,y,np.linspace(0,1,2*n+1))
    block(5,'part_rudder',line(xmin,xmax),line(-width,width),np.linspace(0,1,n+1))
    if len(links)!=n*n or any(a!=[4,5] for a in links.values()):raise ValueError('Unpaired joint')
    h=np.array([v for t,m,v in elems if t==5])-1;p=np.array(list(pts.values()))
    ok=bool(elliptic23.positive(p,h));audit=dict(radialLayers=nr,sharedQuads=len(links),cells=len(h),wallSamples=samples,positiveCorners=ok,scope='two-body local block experiment, outer surfaces are artificial; no flow authorisation')
    (case/'junction29.json').write_text(json.dumps(audit,indent=2))
    if not ok:raise ValueError('Invalid corner Jacobian')
    if not ok:raise ValueError("bad")
    pts,q=elliptic23.smooth(pts,elems,iters=12);audit['smoothing']=q
    import relax29
    pts,audit['relaxation']=relax29.improve(pts,elems)
    audit['separatorPoint']=o.tolist();audit['separatorNormal']=normal.tolist()
    audit['volumeCheck']=screen(pts,elems)
    (case/'junction29.json').write_text(json.dumps(audit,indent=2))
    if audit['volumeCheck']['invalid']:raise ValueError('Interior Jacobian or face-pyramid failure')
    import probe30
    audit['proxy']=probe30.score(pts,elems)
    (case/'junction30.json').write_text(json.dumps(audit,indent=2))
    msh(case/'alternative.msh',pts,elems,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull'),5:(2,'part_rudder'),100:(3,'fluid')})
    path=case/'condition.json';meta=json.loads(path.read_text());meta['patches']=['hull','part_rudder'];path.write_text(json.dumps(meta))
