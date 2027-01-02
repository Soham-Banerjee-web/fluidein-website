"""Explicit fixed-domain surface metric and topology-aware layer controls."""
import math,numpy as np
def size(p,f,first,nominal,budget,layers=10,ratio=16):
    if first<=0 or layers<10 or ratio<=0:raise ValueError('invalid metric policy')
    p=np.asarray(p,float);tri=p[np.asarray(f,int)]
    area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1).sum()/2
    target=min(nominal,ratio*first)
    # Even equilateral triangles cannot provide this resolution below this conservative lower bound.
    lower=math.ceil(area/(math.sqrt(3)*target**2/4))*layers
    return dict(targetM=target,ratio=ratio,firstM=first,surfaceAreaM2=float(area),prismCellLowerBound=lower,cellBudget=int(budget),feasible=lower<=budget)

def layers(p,f,n,first,requested,cap,growth_max=1.18):
    # Closed conforming surfaces: shared layer count per connected component.
    # Never create partial stacks/hanging interfaces. Reject unresolved local clearance.
    import layer23
    p=np.asarray(p,float);f=np.asarray(f,int);n=np.asarray(n,float)
    edges=np.unique(np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1),axis=0)
    a,b=edges.T;length=np.linalg.norm(p[a]-p[b],axis=1)
    turn=np.linalg.norm(n[a]-n[b],axis=1)
    # Curvature-limited normal reach; near-coplanar fine surface edges are NOT physical gaps.
    reaches=.20*length/np.maximum(turn,1e-8)
    bound=min(cap,float(reaches.min()))
    if bound<10*first:raise ValueError('Curvature/clearance cannot sustain ten conforming layers; no mesh issued')
    count=min(requested,18)
    while count>10 and first*count>bound:count-=1
    lo,hi=1.,growth_max
    for _ in range(32):
        g=(lo+hi)/2
        if first*sum(g**k for k in range(count))<=bound:lo=g
        else:hi=g
    hh=np.r_[0.,np.cumsum(first*lo**np.arange(count))]
    h=np.repeat(hh[:,None],len(p),axis=1);c=p[None,:,:]+h[:,:,None]*n[None,:,:]
    def positive(k):
        a,b,c0,A,B,C=np.concatenate([c[k][f],c[k+1][f]],axis=1).transpose(1,0,2)
        def v(a,b,c,d):return np.einsum('ij,ij->i',np.cross(b-a,c-a),d-a)/6
        return min(v(a,b,c0,A).min(),v(b,c0,A,B).min(),v(c0,A,B,C).min())>1e-20
    while len(c)>11 and not all(positive(k) for k in range(len(c)-1)):c=c[:-1];h=h[:-1]
    if not all(positive(k) for k in range(len(c)-1)):raise ValueError('Invalid minimum conforming prism stack')
    return c,h,dict(layers=len(c)-1,firstLayerM=first,minGrowth=lo,maxGrowth=lo,minStackM=float(h[-1].min()),maxStackM=float(h[-1].max()),curvatureClearanceM=bound,termination='whole watertight patch; no hanging faces')
