"""Make a physical donor band between the two unmodified STL walls."""
import json
import numpy as np
from pathlib import Path
from elliptic23 import FACES
from gap29 import audit
from probe30 import score

# Target sizes in metres. The search lattice for all test designs is held fixed.
PLANS = {
    'graded':   (88, 40, 82, .00115, .33, .043),
    'balanced': (96, 46, 88, .00095, .34, .037),
    'aligned':  (108, 54, 94, .00080, .35, .031),
    'root24':   (110, 54, 94, .00080, .35, .031),
    'close':    (110, 54, 94, .00080, .35, .031),
}

def axes(plan):
    nx,ny,nz,dy,_,_=PLANS[plan]
    # Concentrate donor centres along the swept rudder centreline.
    u=np.linspace(-1.,1.,ny+1)
    y=.064*(.64*u+.36*u**3)
    x=np.linspace(-.162,.162,nx+1)
    return x,y,nz

def align(xy,angle):
    # Follow the deflected fin through the inner band. Leave all outer edges fixed.
    x,y=xy.T
    def taper(d,a,b):
        t=np.clip((abs(d)-a)/(b-a),0.,1.)
        return 1-t*t*(3-2*t)
    shift=x*np.tan(np.deg2rad(angle))*taper(x,.118,.162)*taper(y,.020,.064)
    return np.column_stack((x,y+shift))

def background(plan,base,top=.15):
    # Near-wall levels follow the actual hull then expand into open water.
    nx,ny,nz,h,_,_=PLANS[plan]
    r=np.linspace(0.,1.,nz+1)
    height=top-base[:,None]
    if np.min(height)<=nz*h:raise ValueError('Gap mesh does not fit')
    z=base[:,None]+nz*h*r+(height-nz*h*r[-1])*r**2.35
    if not (np.diff(z,axis=1)>0).all():raise ValueError('Folded vertical layer')
    return z

def shell(plan,cols,pivot,hull):
    # Smooth C1 growth back to full extrusion outside the narrow region.
    _,_,_,_,frac,span=PLANS[plan]
    wall=cols[:,:1].copy()
    gap=wall[:,0,2]+pivot[2]-hull(wall[:,0,:2]+pivot[:2])
    if gap.min()<=.002:raise ValueError('Insufficient physical gap')
    root=min(frac,.66*gap.min()/.0204)
    z=wall[:,:,2]
    t=np.clip((z-z.min())/span,0,1)
    factor=root+(1-root)*(3*t*t-2*t*t*t)
    moved=wall+(cols-wall)*factor[:,:,None]
    if not np.array_equal(moved[:,0],wall[:,0]):raise ValueError('Wall moved')
    return moved,dict(plan=plan,wallGapMin=float(gap.min()),shellMin=float(.0204*factor.min()),shellMax=float(.0204*factor.max()),targetNormalSpacing=PLANS[plan][3])

def verify(root,x,ids,pivot,hull,elems,meta,moving,steps):
    # Guard all cell corners, all wall nodes and the end of the commanded sweep.
    q=audit(dict(enumerate(x,1)),elems)
    m=score(dict(enumerate(x,1)),elems)
    print('SHELL32',q,m,flush=True)
    if q['invalid']:raise ValueError('Rudder volume check failed')
    xx=x[ids[:,-1]]
    dtheta=steps*.0001*.5 if moving else 0.
    clearance=[]
    for angle in sorted({0.,dtheta/2,dtheta}):
        c,s=np.cos(angle),np.sin(angle)
        xy=xx[:,:2]@np.array([[c,s],[-s,c]])+pivot[:2]
        clearance.append(float(np.min(xx[:,2]+pivot[2]-hull(xy))))
    meta.update(initialToEndClearanceM=clearance,volume=q,proxy=m)
    (root/'physical32.json').write_text(json.dumps(meta,indent=2,allow_nan=False))
    if min(clearance)<.002:raise ValueError('Shell approaches hull')
    return min(clearance)

