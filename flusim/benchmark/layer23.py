"""Metric-conditioned per-vertex prism columns with unchanged physical wall."""
import numpy as np
def construct(p,f,n,first,layers,cap,growth_max=1.18):
    p=np.asarray(p,float);f=np.asarray(f,int);n=np.asarray(n,float)
    if layers<10 or first<=0:raise ValueError('Invalid layer design')
    edges=np.unique(np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1),axis=0)
    a,b=edges.T;length=np.linalg.norm(p[a]-p[b],axis=1)
    turn=np.linalg.norm(n[a]-n[b],axis=1)
    # Local curvature/edge constraint, bounded by clearance and nominal stack.
    hcap=np.full(len(p),cap)
    local=np.minimum(.35*length,.25*length/np.maximum(turn,.05))
    np.minimum.at(hcap,a,local);np.minimum.at(hcap,b,local)
    # Preserve at least ten equal-height layers; trim the excessive upper growth only.
    while layers>10 and cap<first*layers:layers-=1
    if cap<first*layers:raise ValueError('Physical clearance cannot fit ten first-height layers')
    # A short triangulation edge alone is not a physical clearance.
    # Mark locations where the heuristic conflicts with minimum wall resolution;
    # actual signed-volume and OpenFOAM numerical checks remain mandatory.
    conflict=int(np.sum(hcap<first*layers));hcap=np.maximum(hcap,first*layers)

    lo=np.ones(len(p));hi=np.full(len(p),growth_max)
    for _ in range(22):
        g=(lo+hi)/2;total=first*np.sum(g[None,:]**np.arange(layers)[:,None],axis=0)
        ok=total<=hcap;lo=np.where(ok,g,lo);hi=np.where(ok,hi,g)
    # Limit variation across adjacent columns; only reduce growth.
    for _ in range(6):
        g=lo.copy();np.minimum.at(g,a,lo[b]+.025);np.minimum.at(g,b,lo[a]+.025);lo=g
    heights=np.vstack([np.zeros(len(p)),np.cumsum(first*lo[None,:]**np.arange(layers)[:,None],axis=0)])
    coords=p[None,:,:]+heights[:,:,None]*n[None,:,:]
    def volumes(q):
        a,b,c,A,B,C=q.transpose(1,0,2)
        def v(a,b,c,d):return np.einsum('ij,ij->i',np.cross(b-a,c-a),d-a)/6
        return min(v(a,b,c,A).min(),v(b,c,A,B).min(),v(c,A,B,C).min())
    # All shared vertices use the same column; verify every signed prism partition.
    while len(coords)>11:
        if all(volumes(np.concatenate([coords[k][f],coords[k+1][f]],axis=1))>1e-20 for k in range(len(coords)-1)):break
        coords=coords[:-1];heights=heights[:-1]
    if not all(volumes(np.concatenate([coords[k][f],coords[k+1][f]],axis=1))>1e-20 for k in range(len(coords)-1)):raise ValueError('Inverted metric-conditioned layer')
    return coords,heights,dict(heuristicConflicts=conflict,minGrowth=float(lo.min()),maxGrowth=float(lo.max()),minStackM=float(heights[-1].min()),maxStackM=float(heights[-1].max()),layers=len(coords)-1,firstLayerM=first)
