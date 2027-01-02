"""Control surface and local hull pilot only."""
import os,frame32
kind=os.environ.get('SURFACE','rudder')
joint=kind=='junction'
part='part_rudder' if joint else 'part_'+kind
steps=int(os.environ.get('STEPS','32'))
def prepare():
    import body29,section30,opt31
    case=Path('sweepCase')
    if part=='part_elevator':
        section30.generate_trial(case,18,6,1.1,part,1.38,.18)
        opt31.optimize(case,part,True)
    else:
        panels=24 if joint and os.environ.get('PLAN32')=='root24' else 18
        body29.generate_trial(case,panels,6,1.2,part)
def hull(xy):
    import gap29
    return gap29.hit(Path('sweepCase'),'hull',np.zeros(3),np.eye(3),xy,1)

import sys,numpy as np,json
from pathlib import Path
from elliptic23 import FACES
from itertools import product
def write(path,body,cls='dictionary'):
    path.parent.mkdir(exist_ok=True,parents=True)
    path.write_text('FoamFile\n{ version 2.0; format ascii; class '+cls+'; object '+path.name+'; }\n'+body+'\n')
def seq(xs):return str(len(xs))+'\n(\n'+'\n'.join(map(str,xs))+'\n)\n'
def mesh(root,angle,step,plan=None,moving=False,control=None):
    src=Path('sweepCase/alternative.msh').read_text()
    x=np.array([list(map(float,l.split()[1:])) for l in src.split('$Nodes\n')[1].split('$EndNodes')[0].splitlines()[1:]])
    a=np.deg2rad(angle);c=np.cos(a);s=np.sin(a)
    import surface20
    surf=np.asarray(surface20.read(Path('sweepCase/constant/triSurface')/(part+'.stl'))[0])
    pivot=(surf.min(0)+surf.max(0))/2
    x=x-pivot
    if part!='part_rudder':
        x=x[:,[0,2,1]]
        x[:,1]*=-1
    if plan and not joint:raise ValueError('Physical junction plan on other component')
    frame=frame32.model(Path('sweepCase'),pivot) if plan else control
    origin=np.asarray(frame['hingeLocalM']) if frame else np.zeros(3)
    x=frame32.rotate(x,origin,a*(control['axisLocal'][2] if control else 1))
    if joint:
        import overlap32
        # shell node ordering is a stack of seven per wall vertex
        nxt={};base=set()
        for line in src.split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:]:
            v=list(map(int,line.split()));nodes=[m-1 for m in v[5:]]
            if v[1]==5:
                for a,b in zip(nodes[:4],nodes[4:]):
                    if nxt.setdefault(a,b)!=b:raise ValueError('Split column')
            elif v[3]==4:base.update(nodes)
        layers=[sorted(base)]
        for k in range(6):layers.append([nxt[m] for m in layers[-1]])
        ids=np.asarray(layers).T
        if len(np.unique(ids))!=len(x) or ids.size!=len(x):raise ValueError('Missing column')
        cols=x[ids]
        wall=cols[:,:1,:].copy()
        if not np.allclose(np.linalg.norm(cols[:,-1]-wall[:,0],axis=1),.0204,atol=1e-4):
            raise ValueError('Unexpected radial ordering')
        if plan:
            cols,metrics=overlap32.shell(plan,cols,pivot,hull)
            x[ids]=cols
            elems=[(int(v[1]),int(v[3]),tuple(map(int,v[5:]))) for v in map(str.split,src.split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:])]
            overlap32.verify(root,x,ids,pivot,hull,elems,metrics,moving,steps,origin)
        else:
            factor=.30+.70*np.clip((wall[:,:,2]+.095)/.052,0,1)
            cols[:]=wall+(cols-wall)*factor[:,:,None]
            # Commanded small rotation is about z. Evaluate all wall and fringe nodes.
            x[ids]=cols
            zz=hull(x[:,0:2]+pivot[:2])
            clearance=x[:,2]+pivot[2]-zz
            if clearance.min()<.002:raise ValueError('Fringe enters hull buffer')
            (root/'clearance.json').write_text(json.dumps(dict(minimumNodeGap=float(clearance.min()),rootExtent=.00612,scope='local hull patch, initial nodal check only')))
    if plan:
        ax,ay,Z=overlap32.axes(plan)
        X,Y=len(ax)-1,len(ay)-1
        xy=np.array(list(product(ax,ay)))
        if plan=='aligned':
            xy=overlap32.align(xy,angle,origin[0])
            if np.min(np.diff(xy[:,1].reshape(X+1,Y+1),axis=1))<=0:
                raise ValueError('Folded tangential grid')
        bottom=hull(xy+pivot[:2])-pivot[2]
        z=overlap32.background(plan,bottom)
        p=np.column_stack((np.repeat(xy,Z+1,axis=0),z.ravel()))
        tangents=xy.reshape(X+1,Y+1,2)
        def span(d):
            return [float(d.min()),float(d.max())]
        geo=root/'physical32.json'
        report=json.loads(geo.read_text())
        report.update(frame=frame,gapColumns=frame32.probeCells(frame,xy,X,Y,angle,moving,steps))
        report.update(backgroundShape=[X,Y,Z],backgroundSpacingRangeM=[
            span(np.linalg.norm(np.diff(tangents,axis=0),axis=-1)),
            span(np.linalg.norm(np.diff(tangents,axis=1),axis=-1)),span(np.diff(z,axis=1))],
            solidWallMoved=False,radialLayers=6,fringeColumns=6*(24 if plan=='root24' else 18)**2)
        geo.write_text(json.dumps(report,allow_nan=False,indent=2))
        if max(abs(x[:,0]))>ax[-1]-.008 or max(abs(x[:,1]))>ay[-1]-.008 or max(x[:,2])>.142:raise ValueError('Shell too close to far boundary')
    else:
        extent=np.array([.34,.16,.56 if kind=='elevator' else .28])
        if joint:extent=np.array([.32,.116,.28])
        N=np.ceil(extent/step).astype(int)
        X,Y,Z=map(int,N)
        if control:control['shape']=[X,Y,Z]
        p=np.array(list(product(*(np.linspace(-n*step/2,n*step/2,n+1) for n in N))))
        if np.any(np.max(abs(x),axis=0)+step*2>=N*step/2):raise ValueError('Insufficient background margin')
        if joint:
            b=p.reshape(-1,Z+1,3)
            bottom=hull(b[:,0,:2]+pivot[:2])-pivot[2]
            r=np.linspace(0,1,Z+1)
            b[:,:,2]=bottom[:,None]+(.14-bottom[:,None])*(.48*r+.52*r*r)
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
    if joint:patches['hull'] = []
    for key,(i,v) in faces.items():
        t=tags[key] if i>=bg else 'inlet' if key[-1]<(Y+1)*(Z+1) else 'outlet' if key[0]>=idx(X,0,0) else 'sides'
        if frame and t in ('inlet','outlet'):
            t='inlet' if t=='outlet' else 'outlet'
        if joint and i<bg and all(m%(Z+1)==0 for m in v):t='hull'
        patches[t].append((i,-1,v))
    path=root/'constant/polyMesh'
    internal.sort();nb=len(internal);bounds=[]
    for k,rows in patches.items():
        typ={'fringe':'overset','rudder':'wall','hull':'wall'}.get(k,'patch')
        if not rows:raise ValueError(k)
        bounds.append(f'{k} {{ type {typ}; nFaces {len(rows)}; startFace {len(internal)}; }}')
        internal.extend(rows)
    write(path/'boundary',seq(bounds),'polyBoundaryMesh')
    write(path/'points',seq(['(%.16g %.16g %.16g)'%tuple(v) for v in p]),'vectorField')
    write(path/'faces',seq(['4(%d %d %d %d)'%v for i,j,v in internal]),'faceList')
    write(path/'owner',seq([i for i,j,v in internal]),'labelList')
    write(path/'neighbour',seq([j for i,j,v in internal[:nb]]),'labelList')
    write(path/'cellZones','1\n(\nfin { type cellZone; cellLabels List<label> '+seq(range(bg,count))+'; }\n)','regIOobject')
    return bg,count,frame
def setup(root,angle,step,moving,plan=None,control=None):
    root.mkdir(exist_ok=True)
    bg,total,frame=mesh(root,angle,step,plan,moving,control)
    sysdir=root/'system';const=root/'constant'
    mode=os.environ.get('SEARCH_MODE','fine') if joint else 'native'
    divisions={'native':None,'fine':(320,116,320),'dense':(512,192,512)}[mode]
    write(sysdir/'controlDict',"""application overPimpleDyMFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.0008; deltaT 0.0001;
writeControl timeStep; writeInterval 8; writePrecision 14; runTimeModifiable false;
libs ("liboverset.so");
functions {
 loads {type forces; libs (forces); patches (rudder); rho rhoInf; rhoInf 1025; CofR (0 0 0); writeControl timeStep; writeInterval 1; log true;}
}""")
    if frame:
        control=sysdir/'controlDict'
        control.write_text(control.read_text().replace('functions {','''functions {
 maskAudit {type writeObjects; libs (utilityFunctionObjects); objects (cellMask interpolatedCells); writeOption anyWrite; writeControl timeStep; writeInterval 1;}'''))
    write(sysdir/'fvSchemes',"""ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist {method meshWave;}
oversetInterpolation { method inverseDistance; }
oversetInterpolationSuppressed { grad(p); surfaceIntegrate(phi); }""")
    if divisions:
        f=sysdir/'fvSchemes'
        f.write_text(f.read_text().replace('method inverseDistance;', 'method inverseDistance; searchBoxDivisions (%d %d %d);'%divisions))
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
    if joint:
        for field in ('U','p','zoneID'):
            path=root/'0'/field
            wall='fixedValue; value uniform (0 0 0)' if field=='U' else 'zeroGradient'
            path.write_text(path.read_text().replace(' sides {',' hull { type '+wall+'; }\n sides {'))
    for path in (root/'0'/'U',root/'0'/'p',root/'0'/'zoneID',root/'constant/polyMesh/boundary',sysdir/'controlDict'):
        path.write_text(path.read_text().replace('rudder',part).replace('endTime 0.0008;',f'endTime {steps*.0001:.10f};').replace('writeInterval 8;',f'writeInterval {steps};'))
    if frame:
        origin=frame32.vector(frame['hingeLocalM'])
        for path,token,value in [
            (sysdir/'fvSolution','maxIter 200;','maxIter 400;'),
            (sysdir/'controlDict','CofR (0 0 0)','CofR '+origin),
            (sysdir/'controlDict','rhoInf 1025','rhoInf '+str(frame['rho'])),
            (const/'dynamicMeshDict','origin (0 0 0)','origin '+origin),
            (const/'transportProperties','] 1e-6;','] '+str(frame['nu'])+';'),
            (root/'0/U','(1.5 0 0)',frame32.vector(frame['inflow']))]:
            data=path.read_text()
            if token not in data:raise ValueError('Missing CFD template token '+token)
            path.write_text(data.replace(token,value))
    (root/'pilot.json').write_text(json.dumps(dict(plan=plan,searchMode=mode,divisions=divisions,surface=kind,steps=steps,angle=angle,moving=moving,backgroundSpacing=None if plan else step,requestedSpacing=step,cells=total,backgroundCells=bg,vehicleQualified=False,frame=frame,scope='local STL pilot, model hinge, laminar startup' if frame else 'local STL pilot, assumed centre hinge, laminar startup')))
if __name__=='__main__':prepare();setup(Path('fin30'),int(sys.argv[1]),float(sys.argv[2]),bool(int(sys.argv[3])),os.environ.get('PLAN32') if joint else None)
