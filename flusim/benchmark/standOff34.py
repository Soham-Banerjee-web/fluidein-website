"""Conservative, face-based clearance from the 1 mm search lattice on this hull.

Only mesh coordinates are changed. Source hull, appendage wall faces, boundary
conditions, solver and native hole-cutting logic stay fixed.
"""
import numpy as np
import hull33
from gate32 import require

# A crop of the same integer-millimetre lattice as system/fvSchemes. Extra
# padding in x and y allows complete footprint queries at the search limits.
ORIGIN=np.array([-1.14,-.50,0.])
DX=.001

def hull_envelope(x,f,sign):
    wall=x[f,0].copy()
    wall[:,:,2]*=sign
    height=np.zeros((1200,1000))
    ij=np.floor((wall-ORIGIN)/DX).astype(int)
    # Upper end of the highest occupied voxel. Work in the mirrored z
    # coordinate below the hull. A small further clearance absorbs roundoff.
    for lo,hi in zip(ij.min(1),ij.max(1)):
        if hi[2]<=0 or hi[0]<0 or lo[0]>=len(height):continue
        patch=height[max(0,lo[0]):hi[0]+1,max(0,lo[1]):hi[1]+1]
        np.maximum(patch,(hi[2]+1)*DX,out=patch)
    return height

def deficits(x,g,sign,height,margin):
    v=x.copy()
    v[:,:,2]*=sign
    h=np.concatenate(list(hull33.slabs(v,g)))
    cells=v.reshape(-1,3)[h]
    require(len(cells)>0 and np.isfinite(cells).all() and np.isfinite(height).all(),'Missing or invalid root geometry')
    sel=np.flatnonzero(cells[:,:,2].min(1)<height.max()+margin)
    if not len(sel):return sel,np.zeros(x.shape[:2])
    ij=np.floor((cells[sel,:,:2]-ORIGIN[:2])/DX).astype(int)
    require(ij.size and ij.min()>=0 and (ij.max((0,1))<height.shape).all(),'Collar outside clearance map')
    low=ij.min(1);high=ij.max(1)
    # Bound the whole projected cell, including the change in slope across
    # a face. A centre-only test misses the inside corner of a wide cell.
    z=np.array([height[a:c+1,b:d+1].max() for (a,b),(c,d) in zip(low,high)])+margin
    ids=sel[z>cells[sel,:,2].min(1)]
    shifts=np.zeros(x.shape[:2])
    np.maximum.at(shifts.ravel(),h[sel],z[:,None]-cells[sel,:,2])
    return ids,shifts

def refit(name,x,g,hull,matrix):
    sign,power,decay={'part_rudder':(1,1.85,.93),'part_elevator':(-1,1.10,.86)}[name]
    height=hull_envelope(*hull,sign)
    ids,shifts=deficits(x,g,sign,height,.00016)
    require(not shifts[:,0].any(),'Cannot clear the search grid without moving a physical wall')
    # Use a smooth distribution over the whole column. Never move a single
    # face in isolation. Each shared vertex honours all incident cells.
    s=np.linspace(0.,1.,x.shape[1])**power
    extension=(shifts[:,1:]/s[None,1:]).max(1)
    for _ in range(5):extension=np.maximum(extension,(matrix@extension)*decay)
    y=x.copy()
    y[:,:,2]+=sign*s[None,:]*extension[:,None]
    require(np.array_equal(y[:,0],x[:,0]) and np.isfinite(y).all(),'Modified control wall')
    left,_=deficits(y,g,sign,height,0.)
    require(len(left)==0,'Insufficient voxel clearance')
    return y,dict(latticeM=DX,guardM=.00016,guardedCells=len(ids),maximumDisplacementM=float(extension.max()),
                  beforeOptimisationConflicts=len(left),power=power,decay=decay)

