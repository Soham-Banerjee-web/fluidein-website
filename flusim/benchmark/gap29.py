"""Geometric hex diagnostics and clearance-resolved bridge between actual STL surfaces."""
import numpy as np,json,sys
from pathlib import Path
from itertools import product
from elliptic23 import FACES,CORNERS
from conforming20 import msh
import surface20
def audit(points,elems):
    p=np.asarray([points[i+1] for i in range(len(points))])
    h=np.array([v for typ,tag,v in elems if typ==5],int)-1
    if not len(h) or not np.isfinite(p).all():raise ValueError('Empty or nonfinite mesh')
    signs=np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],[-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
    samples=list(product([-1,1],repeat=3))+list(product([-.5773502691896258,.5773502691896258],repeat=3))+[(0,0,0)]
    weights=np.array([[signs[:,k]*np.prod(1+np.delete(signs*np.array(x),k,axis=1),axis=1)/8 for k in range(3)] for x in samples])
    bad=[];mins=np.full(3,np.inf)
    for start in range(0,len(h),4096):
        a=p[h[start:start+4096]];center=a.mean(1)
        J=np.einsum('sij,bjk->bsik',weights,a-center[:,None,:])
        det=np.einsum('bsi,bsi->bs',np.cross(J[:,:,0],J[:,:,1]),J[:,:,2])
        D=det.min(1);T=np.full(len(a),np.inf);P=T.copy()
        for face in FACES:
            f=a[:,face,:]-center[:,None,:];fc=f.mean(1)
            parts=np.einsum('bsi,bi->bs',np.cross(f,np.roll(f,-1,axis=1)),fc)/6
            T=np.minimum(T,parts.min(1));P=np.minimum(P,parts.sum(1))
        mins=np.minimum(mins,[D.min(),T.min(),P.min()])
        bad.extend((np.flatnonzero((D<=0)|(T<=0)|(P<=0))+start).tolist())
    return dict(cells=len(h),sampledJacobiansPerCell=len(samples),minJacobian=mins[0],minFaceTet=mins[1],minPyramid=mins[2],invalid=len(bad),firstInvalid=bad[:32])
def geometry(case):
    meta=json.loads((case/'condition.json').read_text())
    q=next(v for v in meta['mesh']['gapStudy']['checks'] if set(v['parts'])=={'hull','part_rudder'})
    d=dict(zip(q['parts'],np.array(q['witness'])))
    origin=(d['hull']+d['part_rudder'])/2
    Z=d['part_rudder']-d['hull'];gap=np.linalg.norm(Z);Z/=gap
    if Z[2]<.7:raise ValueError('Unexpected gap orientation')
    Y=np.cross(Z,[1,0,0]);Y/=np.linalg.norm(Y);X=np.cross(Y,Z)
    return origin,np.array([X,Y,Z]),gap
def hit(case,name,o,B,xy,side):
    p,f,_=surface20.read(case/'constant/triSurface'/(name+'.stl'))
    t=((np.asarray(p)-o)@B.T)[np.array(f)]
    a=t[:,0];b=t[:,1]-a;c=t[:,2]-a
    det=b[:,0]*c[:,1]-c[:,0]*b[:,1]
    inv=np.divide(1.,det,out=np.zeros_like(det),where=abs(det)>1e-18)
    out=[]
    for x,y in xy:
        u=((x-a[:,0])*c[:,1]-(y-a[:,1])*c[:,0])*inv
        v=(b[:,0]*(y-a[:,1])-b[:,1]*(x-a[:,0]))*inv
        z=(a[:,2]+u*b[:,2]+v*c[:,2])*side
        valid=z[(inv!=0)&(u>=-1e-8)&(v>=-1e-8)&(u+v<=1+1e-8)&(z>0)]
        if not len(valid):raise ValueError('No opposing surface on ray')
        out.append(valid.min()*side)
    return np.asarray(out)
def gapmesh(case,n):
    o,B,gap=geometry(case);nx,ny,nz=4*n,n,2*n
    X,Y=np.meshgrid(np.linspace(-1.5*gap,1.5*gap,nx+1),np.linspace(-.18*gap,.18*gap,ny+1))
    xy=np.c_[X.ravel(),Y.ravel()];lo=hit(case,'hull',o,B,xy,-1);hi=hit(case,'part_rudder',o,B,xy,1)
    if np.min(hi-lo)<=0:raise ValueError('Interference')
    trials=[]
    for beta in (1.25,.85,.45,0.):
        z=np.linspace(-1,1,nz+1);z=np.tanh(beta*z)/np.tanh(beta) if beta else z
        points={};elems=[]
        for t in z:
            nodes=o+np.c_[xy,lo+(hi-lo)*(.5+.5*t)]@B
            for v in nodes:points[len(points)+1]=v
        def idx(i,j,k):return 1+i+(nx+1)*(j+(ny+1)*k)
        for k,j,i in product(range(nz),range(ny),range(nx)):
            v=tuple(idx(i+x,j+y,k+z) for z in (0,1) for x,y in ((0,0),(1,0),(1,1),(0,1)))
            elems.append((5,100,v))
            for f,tag in zip(FACES,(4 if k==0 else 0,5 if k==nz-1 else 0,3 if j==0 else 0,1 if i==nx-1 else 0,3 if j==ny-1 else 0,2 if i==0 else 0)):
                if tag:elems.append((3,tag,tuple(v[m] for m in f)))
        result=audit(points,elems);trials.append(dict(beta=beta,**result))
        if not result['invalid']:break
    report=dict(trials=trials,minimumClearance=float(min(hi-lo)),maximumClearance=float(max(hi-lo)),firstLayerMin=float(min(hi-lo)*(z[1]-z[0])/2),origin=o.tolist(),scope='local opposing STL patch only',fullVehicle=False)
    (case/'gap29.json').write_text(json.dumps(report,indent=2))
    if result['invalid']:raise ValueError('No valid gap candidate')
    msh(case/'alternative.msh',points,elems,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull'),5:(2,'part_rudder'),100:(3,'fluid')})
    p=case/'condition.json';m=json.loads(p.read_text());m['patches']=['hull','part_rudder'];p.write_text(json.dumps(m))
if __name__=='__main__':gapmesh(Path(sys.argv[1]),int(sys.argv[2]))
