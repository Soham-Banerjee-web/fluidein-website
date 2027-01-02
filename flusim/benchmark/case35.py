"""Create repeatable motion-only and local transient commissioning cases."""
from pathlib import Path
import json,math,sys
import numpy as np
from gate32 import read,require
from overset31 import write
from grid35 import R,E,P,S,SETS,make

def vec(x):return '('+' '.join(format(float(a),'.17g') for a in x)+')'

def plan(kind,mode,refine=1):
    require(kind in SETS and mode in ('crossing','sweep','flow','probe','map','fixed','deflected','stroke','repeat','quarter','corrected','extra') and refine in (1,2,4),'Unrecognised commissioning case')
    water=mode in ('flow','probe','fixed','deflected','stroke','repeat','quarter','corrected','extra')
    # Full, time-resolved extension for a sustained compute allocation.
    # It is never a substitute for the short startup or deflected tests.
    n=(27520 if mode=='stroke' else 32)*refine
    period=.00128 if water and mode!='stroke' else 1.1
    # Angular rates are limited during the local flow test. Geometry traverses
    # the full range with a separate clock and never generates a force estimate.
    omega=2*math.pi/period
    amp=math.degrees(.5/omega) if water and mode!='stroke' else 5.
    if mode=='fixed':amp=0.
    cycles={R:1,E:1,P:1,S:1}
    if kind=='combined':cycles.update({E:2})
    if kind=='reversal':cycles={k:2 for k in SETS[kind]}
    # The two supplied aileron axes already have opposite signs.
    pose={k:dict(amplitude=amp*(-1 if k==E and kind in ('combined','reversal') else 1),omega=omega*cycles[k]) for k in SETS[kind]}
    if mode=='deflected':
        # A measured window of the return stroke. All starting offsets are
        # encoded in the initial grid and measured from original neutral points.
        require(kind in ('rudder','elevator','port','starboard'),'Individual controls only')
        for name in pose:
            sign=-1 if name==E else 1
            pose[name]=dict(amplitude=-5.*sign,omega=2*math.pi/1.1,bias=5.*sign)
    steps=3 if mode in ('probe','map') else (2*n if mode=='repeat' else n)
    if mode in ('quarter','corrected','extra'):
        require(kind in ('port','rudder','elevator'),'Isolated pressure test only')
        steps=n//4
    result=dict(mode=mode,water=water,steps=steps,dt=period/n,period=period,poses=pose,refine=refine)
    if mode=='crossing':
        require(kind in ('combined','reversal'),'Crossing test requires the four collars')
        result.update(start=0.4125,steps=5*refine)
    return result

def configure(root,m,mode,refine=1):
    m.update(plan(m['kind'],mode,refine))
    dt=m['dt'];start=m.get('start',0);end=start+dt*m['steps']
    constant=root/'constant';system=root/'system'
    speed=vec([-m['speed'],0,0])
    motion='';forces=''
    for part,p in m['poses'].items():
        h=m['markers'][part];a=vec(np.array(h['axis'])*p['amplitude']);o=vec(h['pivot'])
        motion+=f""" {part}Zone {{
    solidBodyMotionFunction oscillatingRotatingMotion;
    oscillatingRotatingMotionCoeffs {{ origin {o}; amplitude {a}; omega {p['omega']:.17g}; }}
 }}\n"""
        if m['water']:
            forces+=f""" {part}Load {{type forces; libs (forces); patches ({part}); rho rhoInf; rhoInf {m['rho']}; CofR {o}; writeControl timeStep; writeInterval 1; log false;}}\n"""
    write(constant/'dynamicMeshDict','''dynamicFvMesh dynamicOversetFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
solver multiSolidBodyMotionSolver;
multiSolidBodyMotionSolverCoeffs {
'''+motion+'}')
    write(constant/'transportProperties',f"transportModel Newtonian; nu [0 2 -1 0 0 0 0] {m['nu']:.17g};")
    write(constant/'turbulenceProperties','simulationType laminar;')
    app='overPimpleDyMFoam' if m['water'] else 'moveDynamicMesh'
    write(system/'controlDict',f"""application {app};
startFrom startTime; startTime {start}; stopAt endTime; endTime {end:.17g};
deltaT {dt:.17g}; adjustTimeStep no; writeControl timeStep; writeInterval {m['steps']};
writePrecision 15; timePrecision 13; runTimeModifiable false;
libs ("liboverset.so" "/study/libFlusim35.so");
functions {{
 track {{type track35; measureFlow {'true' if m['water'] else 'false'}; nu {m['nu']:.17g};
         executeControl timeStep; executeInterval 1; writeControl timeStep; writeInterval 1;}}
 {forces}
}}""")
    write(system/'fvSchemes',"""ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes {default Gauss linear limited 0.5;}
interpolationSchemes {default linear;}
snGradSchemes {default limited 0.5;}
wallDist {method meshWave;}
oversetInterpolation {method cellVolumeWeight; allowHoleDonors false;}
oversetInterpolationSuppressed {grad(p); surfaceIntegrate(phi);}
""")
    write(system/'fvSolution',"""solvers {
 "(p|pFinal|pcorr|pcorrFinal)" {solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0; maxIter 400;}
 "(U|UFinal)" {solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0;}
}
PIMPLE {momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; correctPhi false; oversetAdjustPhi true;}
""")
    if mode in ('corrected','extra'):
        passes=2 if mode=='corrected' else 5
        d=system/'fvSolution'
        d.write_text(d.read_text().replace('nNonOrthogonalCorrectors 0;', f'nNonOrthogonalCorrectors {passes};'))
    zid='nonuniform List<scalar> '+str(m['cells'])+'\n(\n'+''.join((str(i)+'\n')*(b-a) for i,(a,b) in enumerate(m['ranges'].values()))+')'
    for field,dim,init in [('U','0 1 -1','uniform '+speed),('p','0 2 -2','uniform 0'),('zoneID','0 0 0',zid)]:
        bc=''
        for k in m['tags']:
            b='zeroGradient'
            if k=='fringe':b='overset'
            elif field=='U':
                if k=='hull':b='fixedValue; value uniform (0 0 0)'
                elif k in m['poses']:b='movingWallVelocity; value uniform (0 0 0)'
                elif k in ('inlet','outer'):b='fixedValue; value uniform '+speed
            elif k=='outlet' and field=='p':b='fixedValue; value uniform 0'
            bc+=k+' {type '+b+';}\n'
        write(root/str(start)/field,'dimensions ['+dim+' 0 0 0 0];\ninternalField '+init+';\nboundaryField {\n'+bc+'}','volVectorField' if field=='U' else 'volScalarField')
    (root/'case35.json').write_text(json.dumps(m,indent=2,allow_nan=False))
    print('CASE35',m['kind'],mode,m['cells'],dt,end,m['digest'],flush=True)
if __name__=='__main__':
    root=Path('moving35')
    require(not root.exists(),'Refusing to mix motion traces')
    kind,mode=sys.argv[1:3];level=int(sys.argv[3]) if len(sys.argv)>3 else 1
    motion=plan(kind,mode,level)
    bias={k:v['bias'] for k,v in motion['poses'].items() if 'bias' in v}
    configure(root,make(root,kind,bias=bias),mode,level)
