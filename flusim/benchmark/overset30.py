"""Isolated 3-D STL rudder pilot. Not a full vehicle or performance dataset."""
import sys,numpy as np,json
from pathlib import Path
from elliptic23 import FACES
from itertools import product
def write(path,body,cls='dictionary'):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text('FoamFile\n{ version 2.0; format ascii; class '+cls+'; object '+path.name+'; }\n'+body+'\n')
def seq(xs):return str(len(xs))+'\n(\n'+'\n'.join(map(str,xs))+'\n)\n'
def mesh(root,angle,step):
    src=Path('sweepCase/alternative.msh').read_text()
    x=np.array([list(map(float,l.split()[1:])) for l in src.split('$Nodes\n')[1].split('$EndNodes')[0].splitlines()[1:]])
    a=np.deg2rad(angle);c=np.cos(a);s=np.sin(a)
    pivot=(x.min(0)+x.max(0))/2
    x=(x-pivot)@np.array([[c,s,0],[-s,c,0],[0,0,1]])
    # Pilot hinge at bounding-box centre, subject to replacement with measured hinge.
    N=np.ceil(np.array([.34,.16,.28])/step).astype(int)
    X,Y,Z=map(int,N)
    p=np.array(list(product(*(np.linspace(-n*step/2,n*step/2,n+1) for n in N))))
    if np.any(np.max(abs(x),axis=0)+step*2>=N*step/2):raise ValueError('Insufficient background margin')
    off=len(p);p=np.vstack([p,x])
    def idx(i,j,k):return (i*(Y+1)+j)*(Z+1)+k
    delta=tuple(idx(i,j,k) for k in [0,1] for i,j in [(0,0),(1,0),(1,1),(0,1)])
    faces={};internal=[];tags={};count=0
    def cell(nodes):
        nonlocal count
        for F in FACES:
            face=tuple(nodes[i] for i in F);key=tuple(sorted(face))
            if key in faces:
                owner,old=faces.pop(key);internal.append((owner,count,old))
            else:faces[key]=(count,face)
        count+=1
    for i,j,k in product(range(X),range(Y),range(Z)):
        b=idx(i,j,k);cell(tuple(b+t for t in delta))
    bg=count
    for line in src.split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:]:
        v=list(map(int,line.split()));nodes=tuple(i+off-1 for i in v[5:])
        if v[1]==5:cell(nodes)
        elif v[1]==3:tags[tuple(sorted(nodes))]='rudder' if v[3]==4 else 'fringe'
    patches={k:[] for k in ('fringe','rudder','inlet','outlet','sides')}
    for key,(i,v) in faces.items():
        t=tags[key] if i>=bg else 'inlet' if key[-1]<(Y+1)*(Z+1) else 'outlet' if key[0]>=idx(X,0,0) else 'sides'
        patches[t].append((i,-1,v))
    path=root/'constant/polyMesh'
    internal.sort();nb=len(internal);bounds=[]
    for k,rows in patches.items():
        typ={'fringe':'overset','rudder':'wall'}.get(k,'patch')
        if not rows:raise ValueError(k)
        bounds.append(f'{k} {{ type {typ}; nFaces {len(rows)}; startFace {len(internal)}; }}')
        internal.extend(rows)
    write(path/'boundary',seq(bounds),'polyBoundaryMesh')
    write(path/'points',seq(['(%.16g %.16g %.16g)'%tuple(v) for v in p]),'vectorField')
    write(path/'faces',seq(['4(%d %d %d %d)'%v for i,j,v in internal]),'faceList')
    write(path/'owner',seq([i for i,j,v in internal]),'labelList')
    write(path/'neighbour',seq([j for i,j,v in internal[:nb]]),'labelList')
    write(path/'cellZones','1\n(\nfin { type cellZone; cellLabels List<label> '+seq(range(bg,count))+'; }\n)','regIOobject')
    return bg,count
def setup(root,angle,step,moving):
    bg,total=mesh(root,angle,step)
    sysdir=root/'system';const=root/'constant'
    write(sysdir/'controlDict',"""application overPimpleDyMFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.0008; deltaT 0.0001;
writeControl timeStep; writeInterval 8; writePrecision 14; runTimeModifiable false;
libs ("liboverset.so");
functions {
 loads {type forces; libs (forces); patches (rudder); rho rhoInf; rhoInf 1025; CofR (0 0 0); writeControl timeStep; writeInterval 1; log true;}
}""")
    write(sysdir/'fvSchemes',"""ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist {method meshWave;}
oversetInterpolation { method inverseDistance; }
oversetInterpolationSuppressed { grad(p); surfaceIntegrate(phi); }""")
    write(sysdir/'fvSolution',"""solvers {
 "(p|pFinal|pcorr|pcorrFinal)" { solver PBiCGStab; preconditioner DILU; tolerance 1e-7; relTol 0; maxIter 200; }
 "(U|UFinal)" {solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0;}
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; correctPhi false; oversetAdjustPhi true; }""")
    write(const/'transportProperties','transportModel Newtonian; nu [0 2 -1 0 0 0 0] 1e-6;')
    write(const/'turbulenceProperties','simulationType laminar;')
    write(const/'dynamicMeshDict',"""dynamicFvMesh dynamicOversetFvMesh;
motionSolverLibs ("libfvMotionSolvers.so");
solver multiSolidBodyMotionSolver;
multiSolidBodyMotionSolverCoeffs { fin { solidBodyMotionFunction rotatingMotion;
rotatingMotionCoeffs { origin (0 0 0); axis (0 0 1); omega %s; } } }"""%('0.5' if moving else '0'))
    for name,dim,init,wall,inlet,outlet in [
      ('U','0 1 -1','uniform (1.5 0 0)','movingWallVelocity; value uniform (0 0 0)','fixedValue; value uniform (1.5 0 0)','zeroGradient'),
      ('p','0 2 -2','uniform 0','zeroGradient','zeroGradient','fixedValue; value uniform 0'),
      ('zoneID','0 0 0','nonuniform List<scalar> '+seq([0]*bg+[1]*(total-bg)),'zeroGradient','zeroGradient','zeroGradient')]:
        write(root/'0'/name,f"""dimensions [{dim} 0 0 0 0];
internalField {init};
boundaryField {{
 fringe {{ type overset; }}
 rudder {{type {wall};}}
 inlet {{type {inlet};}}
 outlet {{type {outlet};}}
 sides {{type zeroGradient;}}
}}""",'volVectorField' if name=='U' else 'volScalarField')
    (root/'pilot.json').write_text(json.dumps(dict(angle=angle,moving=moving,backgroundSpacing=step,cells=total,backgroundCells=bg,vehicleQualified=False,scope='isolated STL rudder, centre hinge, 8 laminar startup steps')))
if __name__=='__main__':setup(Path('fin30'),int(sys.argv[1]),float(sys.argv[2]),bool(int(sys.argv[3])))
