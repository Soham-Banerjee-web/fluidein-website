"""Adaptive36. Startup and projection tests on the frozen Adaptive35 control cuts."""
from pathlib import Path
import sys, json, math
import numpy as np
from case35 import configure,plan,vec,write
from gate32 import require
from grid35 import make,SETS,E

PROFILES=('ramp','conserve','matched','condition','cycle','repeat36','stroke36')
def prescription(kind,stage):
    require(kind in SETS and stage in PROFILES,'Unknown Adaptive36 test')
    refine=4 if E in SETS[kind] else 1
    long=stage=='stroke36'
    p=plan(kind,'stroke' if long else 'flow',refine)
    # Startup is a numerical conditioning interval. It is never a source
    # of hydrodynamic coefficients. Use a time-resolved ramp for large strokes.
    count=p['steps']
    diagnostic=stage in ('ramp','conserve','matched')
    ramp=(5000 if long else 8 if diagnostic else 16)*refine
    steps=8 if diagnostic else 16 if stage=='condition' else ramp+(2 if stage=='repeat36' else 1)*count
    p.update(mode=stage,steps=steps,ramp=ramp,pressurePasses=2,
             correctFringe=stage=='conserve',hullConstraint36=stage not in ('ramp','conserve'),application36='flusimFoam36')
    return p

def speed_factor(m,t):
    x=np.clip(np.asarray(t)/(m['ramp']*m['dt']),0.,1.)
    return x**3*(10.+x*(-15.+6.*x))

def command(m,s,t):
    # Apply the half-cosine profile to angular *rate*. Its integral makes
    # both the starting rate and acceleration zero, and preserves the rate cap.
    tr=m['ramp']*m['dt']
    u=np.minimum(np.asarray(t),tr)
    phase=.5*(u-tr/np.pi*np.sin(np.pi*u/tr))+np.maximum(0.,np.asarray(t)-tr)
    return s['amplitude']*np.sin(s['omega']*phase)

def substitute(file,old,new,n=1):
    text=file.read_text()
    require(text.count(old)==n,'Unexpected input in '+file.name+' for '+old)
    file.write_text(text.replace(old,new))

def create(root,m,stage):
    p=prescription(m['kind'],stage)
    configure(root,m,'stroke' if stage=='stroke36' else 'flow',p['refine'])
    control=root/'system/controlDict'
    dt=m['dt']; steps=p['steps']
    substitute(control,'application overPimpleDyMFoam;', 'application flusimFoam36;')
    substitute(control,f"endTime {dt*m['steps']:.17g};",f"endTime {dt*steps:.17g};")
    substitute(control,f"writeInterval {m['steps']};",f"writeInterval {steps};")
    m.update(p)
    motion=''
    times=dt*np.arange(steps+2)
    for part,s in m['poses'].items():
        h=m['markers'][part];a=np.array(h['axis'])
        require(np.count_nonzero(a)==1 and np.linalg.norm(a)==1,'Multiple Euler rotations are unsupported')
        path='constant/'+part+'36.dat'
        angles=command(m,s,times)
        body=''.join(f"({t:.17g} ((0 0 0) {vec(ang*a)}))\n" for t,ang in zip(times,angles))
        (root/path).write_text('(\n'+body+')\n')
        motion+=f""" {part}Zone {{
    solidBodyMotionFunction tabulated6DoFMotion;
    tabulated6DoFMotionCoeffs {{ CofG {vec(h['pivot'])}; timeDataFileName "{path}"; }}
 }}\n"""
    write(root/'constant/dynamicMeshDict','''dynamicFvMesh dynamicOversetFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
solver multiSolidBodyMotionSolver;
multiSolidBodyMotionSolverCoeffs {
'''+motion+'}')
    u=root/'0/U'
    speed=vec([-m['speed'],0,0])
    substitute(u,'internalField uniform '+speed,'internalField uniform (0 0 0)')
    grid=dt*np.arange(m['ramp']+1)
    table='\n'.join(f"({t:.17g} {vec([-m['speed']*f,0,0])})" for t,f in zip(grid,speed_factor(m,grid)))
    substitute(u,'type fixedValue; value uniform '+speed,
               'type uniformFixedValue; uniformValue table (\n'+table+'\n); value uniform (0 0 0)',2)
    if m['correctFringe']:
        substitute(root/'0/p','fringe {type overset;}','fringe {type overset; fluxCorrection true; zone 0;}')
    d=root/'system/fvSolution'
    substitute(d,'nNonOrthogonalCorrectors 0;',f"nNonOrthogonalCorrectors {m['pressurePasses']};")
    if m['hullConstraint36']:
        substitute(d,'oversetAdjustPhi true;', 'oversetAdjustPhi true; hullConstraint36 true;')
    (root/'case35.json').write_text(json.dumps(m,indent=2,allow_nan=False))
    print('CASE36',m['kind'],stage,m['cells'],steps,dt,m['ramp'],m['correctFringe'],flush=True)

if __name__=='__main__':
    part,stage=sys.argv[1:]
    root=Path('moving35')
    require(not root.exists(),'Old motion traces')
    prescription(part,stage)
    create(root,make(root,part),stage)
