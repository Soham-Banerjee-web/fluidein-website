"""Local constrained mesh optimisation. Native checkMesh remains authoritative."""
import numpy as np,json,sys
from pathlib import Path
from elliptic23 import FACES,CORNERS,face_pairs,EDGES
from scipy.optimize import minimize
import gap29,conforming20

def read(case):
    src=(case/'alternative.msh').read_text()
    p=np.array([list(map(float,l.split()[1:])) for l in src.split('$Nodes\n')[1].split('$EndNodes')[0].splitlines()[1:]])
    elems=[(int(v[1]),int(v[3]),tuple(map(int,v[5:]))) for v in map(str.split,src.split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:])]
    return p,elems

def optimize(case,kind,outer=False,quality33=False):
    import torch as t
    t.set_num_threads(2)
    p,elem=read(case);orig=p.copy()
    h=np.array([v for typ,m,v in elem if typ==5])-1
    fixed=np.unique([v for typ,m,v in elem if typ==3 and (not outer or m>=4)])-1
    f,i,j=face_pairs(h)
    # Associate internal faces with both adjacent cells using sorted vertex indices.
    keys={tuple(sorted(v)) for v in f}
    mask=np.array([[tuple(sorted(v[list(k)])) in keys for k in FACES] for v in h])
    def norm(x):return t.linalg.vector_norm(x,dim=-1).clamp_min(1e-22)
    def dot(a,b):return (a*b).sum(-1)
    def cross(a,b):return t.linalg.cross(a,b)
    def shape(x,internal):
        q=x[:,list(FACES)]
        mid=q.mean(2);u=q-mid[:,:,None];r=cross(u,u.roll(-1,2))
        area=r.sum(2)*.5;ar=norm(area)
        weights=dot(r,area[:,:,None])
        fc=mid+((u+u.roll(-1,2))*weights[:,:,:,None]).sum(2)/(6*ar[:,:,None]**2)
        origin=fc.mean(1)
        vol=dot(area,fc-origin[:,None])
        cc=origin+.75*((fc-origin[:,None])*vol[:,:,None]).sum(1)/vol.sum(1).clamp_min(1e-24)[:,None]
        avg=(ar*internal).sum(1)/internal.sum(1).clamp_min(1)
        A=area*internal[:,:,None]/avg.clamp_min(1e-20)[:,None,None]
        mat=A.transpose(1,2)@A
        det=dot(mat[:,0],cross(mat[:,1],mat[:,2]))/8
        # Normalised signed corner and face-pyramid margins.
        a,b,c,d=np.array(CORNERS).T
        X=x[:,b]-x[:,a];Y=x[:,c]-x[:,a];Z=x[:,d]-x[:,a]
        jac=dot(cross(X,Y),Z)/(norm(X)*norm(Y)*norm(Z))
        tri=dot(r,mid[:,:,None]-cc[:,None,None])/(norm(r)*norm(mid-cc[:,None])[:,:,None])
        if kind=='part_elevator' or quality33:
            # Both alternate diagonals must admit positive tetrahedral splits
            # using the adjacent volume centroid, on both sides of each face.
            diag=cross(q.roll(-1,2)-q,q.roll(-2,2)-q)
            margin=dot(diag,q-cc[:,None,None])/(norm(diag)*norm(q-cc[:,None,None]))
            tri=t.cat([tri,margin],dim=2)
        if quality33:
            # Distinguish warped and reflex quads from cell-volume defects.
            # Signed corner turns and face area collapse are differentiable.
            turn=dot(diag,area[:,:,None])/(norm(diag)*ar[:,:,None])
            flat=2*ar/norm(r).sum(2).clamp_min(1e-22)
            tri=t.cat([tri,turn,(flat-.80)[:,:,None]],dim=2)
        return cc,det,jac,tri
    def faces(q,a,b):
        mid=q.mean(1);u=q-mid[:,None];r=cross(u,u.roll(-1,1));area=r.sum(1)*.5
        fc=mid+((u+u.roll(-1,1))*dot(r,area[:,None])[:,:,None]).sum(1)/(6*norm(area)[:,None]**2)
        d=b-a;cos=abs(dot(d,area))/(norm(d)*norm(area))
        l=abs(dot(fc-a,area));m=abs(dot(fc-b,area))
        w=t.minimum(l,m)/(l+m).clamp_min(1e-24)
        return cos,w
    history=[]
    def scan():
        P=t.tensor(p);cs=[];ds=[];js=[];ts=[]
        for s in range(0,len(h),4000):
            cc,det,jac,tri=shape(P[h[s:s+4000]],t.tensor(mask[s:s+4000]))
            cs.append(cc);ds.append(det);js.append(jac.amin(1));ts.append(tri.amin((1,2)))
        C,D,J,T=map(t.cat,(cs,ds,js,ts))
        cos,w=faces(P[f],C[i],C[j])
        bad=((cos<.455)|(w<.057)).numpy()
        ids=np.unique(np.r_[np.flatnonzero(((D<.00112)|(J<.005)|(T<.008)).numpy()),i[bad],j[bad]])
        history.append(dict(maxAngle=float(t.rad2deg(t.acos(cos.min()))),minWeight=float(w.min()),minDet=float(D.min()),targets=len(ids)))
        print(history[-1],flush=True)
        return ids
    ids=scan()
    for step in range(5):
        if not len(ids):break
        free=np.setdiff1d(h[ids],fixed)
        if not len(free):break
        hit=np.isin(h,free).any(1)
        use=hit[i]|hit[j]
        cells=np.unique(np.r_[np.flatnonzero(hit),i[use],j[use]])
        nodes,local=np.unique(h[cells],return_inverse=True);local=local.reshape(-1,8)
        idx=np.searchsorted(nodes,free);fi=np.searchsorted(nodes,f[use])
        ai=np.searchsorted(cells,i[use]);bi=np.searchsorted(cells,j[use])
        base=t.tensor(p[nodes]);inside=t.tensor(mask[cells])
        edges=local[:,list(EDGES)].reshape(-1,2)
        size=np.full(len(nodes),np.inf)
        lengths=np.linalg.norm(p[nodes[edges[:,0]]]-p[nodes[edges[:,1]]],axis=1)
        for k in (0,1):np.minimum.at(size,edges[:,k],lengths)
        scale=t.tensor(size[idx,None])
        def objective(y):
            u=t.tensor(y.reshape(-1,3),requires_grad=True);pos=base.clone();pos[idx]=base[idx]+scale*u
            cc,det,jac,tri=shape(pos[local],inside)
            co,w=faces(pos[fi],cc[ai],cc[bi])
            def pen(x):return t.relu(x).square().sum()
            loss=pen((.475-co)*4)+pen((.067-w)*12)+pen(1-det/.0012)+pen((.035-jac)*12)+pen((.035-tri)*12)+.0003*u.square().sum()
            loss.backward()
            return loss.item(),u.grad.numpy().ravel()
        result=minimize(objective,np.zeros(3*len(free)),method='L-BFGS-B',jac=True,bounds=[(-.55,.55)]*(3*len(free)),options={'maxiter':100,'ftol':1e-11,'maxcor':8})
        if not np.isfinite(result.fun):raise ValueError('Nonfinite mesh objective')
        before=p[free].copy()
        for alpha in (1.,.6,.3,.1):
            p[free]=before+alpha*result.x.reshape(-1,3)*scale.numpy()
            if not gap29.audit(dict(enumerate(p[nodes],1)),[(5,100,v+1) for v in local])['invalid']:break
        else:p[free]=before;break
        ids=scan()
    pts=dict(enumerate(p,1));audit=gap29.audit(pts,elem)
    if not np.array_equal(p[fixed],orig[fixed]) or audit['invalid']:raise ValueError('Wall or volume violation')
    (case/'optimization31.json').write_text(json.dumps(dict(history=history,volume=audit,maxMove=float(np.linalg.norm(p-orig,axis=1).max()),fixedVertices=len(fixed),nativeRequired=True),indent=2))
    names={1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull' if kind=='junction' else kind),100:(3,'fluid')}
    if kind=='junction':names[5]=(2,'part_rudder')
    conforming20.msh(case/'alternative.msh',pts,elem,names)
def build(case,k,n):
    import component29,junction30,section30
    if k=='junction' and n in (10,14):junction30.trial(case,n,.81,10,6,1.,-.4,.92)
    elif k=='junction':return junction30.trial(case,6)
    elif k=='part_elevator':section30.generate_trial(case,n,3,.42,k,1.38,.18)
    else:return component29.build(case,k,n)
    optimize(case,k,k=='part_elevator')
if __name__=='__main__':build(Path(sys.argv[1]),sys.argv[2],int(sys.argv[3]))
