"""Isolated 2D external SST benchmark: public NASA plate data and tripped NACA0012 forces."""
import sys,json,math,re,zipfile,gzip,hashlib
from pathlib import Path
import numpy as np
from foamcase import write
from conforming20 import msh
def numeric_rows(path,n):
    out=[]
    for line in path.read_text(errors='replace').splitlines():
        try:a=list(map(float,line.split()))
        except ValueError:continue
        if len(a)>=n:out.append(a[:n])
    return np.asarray(out,float)
def read_grid(zipname,ni):
    with zipfile.ZipFile(zipname) as z:
        hits=[f for f in z.namelist() if re.search(r'n0012_'+str(ni)+r'-\d+\.p2dfmt(?:\.gz)?$',f,re.I)]
        if len(hits)!=1:raise ValueError('Missing expected NASA structured grid')
        raw=z.read(hits[0]);raw=gzip.decompress(raw) if hits[0].endswith('.gz') else raw
    a=np.fromstring(raw.decode().replace('D','E'),sep=' ');nx,ny=map(int,a[1:3]);assert int(a[0])==1 and nx==ni and len(a)==3+2*nx*ny
    return np.stack((a[3:3+nx*ny].reshape(ny,nx),a[3+nx*ny:].reshape(ny,nx)),axis=-1)
def mesh(case,P,wall_edges,foil=False):
    nj,ni=P.shape[:2];ids={};points={};elements=[];cells=[];edges={}
    def node(j,i,k):
        a=tuple(P[j,i]);key=(round(a[0],12),round(a[1],12),k)
        if key not in ids:ids[key]=len(ids)+1;points[ids[key]]=(a[0],a[1],k*.01)
        return ids[key]
    for j in range(nj-1):
        for i in range(ni-1):
            q=[(j,i),(j,i+1),(j+1,i+1),(j+1,i)]
            coords=np.array([P[x] for x in q])
            if np.cross(coords[1]-coords[0],coords[3]-coords[0])<0:q=q[::-1]
            a=tuple(node(*x,0) for x in q);b=tuple(node(*x,1) for x in q)
            if len(set(a+b))!=8:raise ValueError('Degenerate external cell')
            elements.extend([(5,100,a+b),(3,3,a[::-1]),(3,3,b)])
            for u in range(4):
                v=(u+1)%4;key=tuple(sorted((a[u],a[v])))
                edges.setdefault(key,[]).append((q[u],q[v],(a[u],a[v],b[v],b[u])))
    counts={}
    for edge,items in edges.items():
        if len(items)==2:continue
        if len(items)!=1:raise ValueError('Nonmanifold external edge')
        u,v,f=items[0];name='wall' if tuple(sorted((u,v))) in wall_edges else 'far'
        if not foil and name=='far':
            name='inlet' if u[1]==v[1]==0 else 'outlet' if u[1]==v[1]==ni-1 else 'far'
        tag={'wall':1,'far':2,'inlet':4,'outlet':5}[name];elements.append((3,tag,f));counts[name]=counts.get(name,0)+1
    names={1:(2,'wall'),2:(2,'far'),3:(2,'frontBack'),100:(3,'fluid')}
    if not foil:names.update({4:(2,'inlet'),5:(2,'outlet')})
    msh(case/'alternative.msh',points,elements,names)
    return counts
def prepare(case,kind,level,alpha,mode,ref,grid=None):
    case.mkdir(exist_ok=True);nu=1/6e6 if kind=='foil' else 1/1.1e7;U=(math.cos(math.radians(alpha)),math.sin(math.radians(alpha)),0);u='('+' '.join(map(str,U))+')'
    if kind=='foil':
        P=read_grid(grid,225 if level=='standard' else 449);nj,ni=P.shape[:2];wake=3*(ni-1)//14
        assert np.max(np.abs(P[0,:wake+1]-P[0,-1:-wake-2:-1]))<1e-7,'Wake cut does not match'
        # Match coordinates on wake cut to round-off, not geometrical movement of foil.
        P[0,-1:-wake-2:-1]=P[0,:wake+1]
        target=2*30*nu/.04
        dist=np.linalg.norm(P[:,wake+2:ni-wake-2]-P[0,wake+2:ni-wake-2],axis=-1).mean(axis=1)
        j=int(np.argmin(np.abs(dist[1:]-target)))+1
        P=np.concatenate([P[:1],P[j:]],axis=0)
        # Smooth radial compression only beyond 15 chords; preserve near-field coordinates.
        origin=np.array([.5,0.]);D=P-origin;R=np.linalg.norm(D,axis=-1);outer=R>15
        Rnew=R.copy();Rnew[outer]=15+15*np.log1p((R[outer]-15)/15)
        P=origin+D*(Rnew/np.maximum(R,1e-30))[...,None]
        wall={((0,i),(0,i+1)) for i in range(wake,ni-1-wake)}
    else:
        nx=320 if level=='standard' else 640;ny=64 if level=='standard' else 96
        x=np.linspace(0,1,nx+1);first=2*30*nu/.04
        lo,hi=1.,2.
        for _ in range(50):
            g=(lo+hi)/2
            if first*sum(g**k for k in range(ny))<.2:lo=g
            else:hi=g
        y=np.r_[0,np.cumsum(first*lo**np.arange(ny))];X,Y=np.meshgrid(x,y);P=np.stack([X,Y],-1)
        wall={((0,i),(0,i+1)) for i in range(nx)}
    counts=mesh(case,P,wall,kind=='foil');w=lambda n,b,c='dictionary':write(case/n,b,c)
    w('system/controlDict',f'''application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 2500; deltaT 1; writeControl timeStep; writeInterval 2500; writeFormat ascii; writePrecision 17; writeCompression off; runTimeModifiable false;
functions {{
 forceCoeffs {{type forceCoeffs; libs ("libforces.so"); patches (wall); rho rhoInf; rhoInf 1; CofR (.25 0 0); dragDir {u}; liftDir ({-U[1]} {U[0]} 0); pitchAxis (0 0 1); magUInf 1; lRef 1; Aref .01; writeControl timeStep; writeInterval 10;}}
 wallShearStress {{type wallShearStress; libs ("libfieldFunctionObjects.so"); patches (wall); writeControl writeTime;}}
 yPlus {{type yPlus; libs ("libfieldFunctionObjects.so"); writeControl writeTime;}}
}}''')
    w('system/fvSchemes','ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none; div(phi,U) bounded Gauss linearUpwind grad(U); div(phi,k) bounded Gauss upwind; div(phi,omega) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} wallDist {method meshWave;}')
    w('system/fvSolution','solvers {p {solver GAMG; tolerance 1e-9; relTol .01; smoother GaussSeidel;} "(U|k|omega)" {solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol .01;}} SIMPLE {nNonOrthogonalCorrectors 2; pRefCell 0; pRefValue 0;} relaxationFactors {fields {p .3;} equations {U .6; k .5; omega .5;}}')
    w('constant/transportProperties',f'transportModel Newtonian; nu [0 2 -1 0 0 0 0] {nu};')
    w('constant/turbulenceProperties','simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }')
    def fld(name,dim,value,wallbc,cls='volScalarField'):
        far=f'type freestream; freestreamValue uniform {value}; value uniform {value};' if name!='p' else 'type freestreamPressure; value uniform 0;'
        extra='' if kind=='foil' else f'inlet {{type fixedValue; value uniform {value};}} outlet {{type zeroGradient;}}'
        if name=='p' and kind!='foil':extra='inlet {type zeroGradient;} outlet {type fixedValue; value uniform 0;}'
        w('0/'+name,f'dimensions {dim}; internalField uniform {value}; boundaryField {{wall {{{wallbc}}} far {{{far}}} frontBack {{type empty;}} {extra}}}',cls)
    fld('U','[0 1 -1 0 0 0 0]',u,'type noSlip;','volVectorField')
    fld('p','[0 2 -2 0 0 0 0]',0,'type zeroGradient;')
    fld('k','[0 2 -2 0 0 0 0]',.000015,'type kqRWallFunction; value uniform .000015;')
    fld('omega','[0 0 -1 0 0 0 0]',1.,'type omegaWallFunction; value uniform 1;')
    fld('nut','[0 2 -1 0 0 0 0]',nu,'type nutUSpaldingWallFunction; value uniform 0;' if mode=='spalding' else 'type nutkWallFunction; value uniform 0;')
    (case/'external26.json').write_text(json.dumps(dict(kind=kind,grid=level,alpha=alpha,mode=mode,nu=nu,reference=str(ref.resolve()),referenceSHA256=hashlib.sha256(ref.read_bytes()).hexdigest(),patchFaceCounts=counts,productionEnabled=False,domainConditioning='plate tangential/core refinement; foil outer coordinates compressed beyond 15 chords, domain sensitivity not established',scope='incompressible external flow benchmark; airfoil is not a submerged experimental hydrofoil'),indent=2))
def patch(case):
    p=case/'constant/polyMesh/boundary';s=p.read_text()
    for name,typ in [('wall','wall'),('frontBack','empty')]:
        s,n=re.subn(r'(\b'+name+r'\s*\{[^}]*?\btype\s+)\w+(\s*;)',lambda m:m[1]+typ+m[2],s);assert n==1
    p.write_text(s)
def report(case):
    qpath=case/'external26.json';q=json.loads(qpath.read_text());ref=Path(q['reference']);log=(case/'log.simpleFoam').read_text();assert 'End' in log and not re.search(r'FOAM FATAL|floating point exception(?! trapping)',log,re.I)
    force=next((case/'postProcessing/forceCoeffs').rglob('coefficient.dat'));a=numeric_rows(force,3);assert len(a)>=30
    # OpenCFD coefficient.dat columns Time Cd Cs Cl ... verify the actual header.
    header=next(x for x in force.read_text().splitlines() if x.startswith('#') and 'Time' in x and 'Cd' in x and 'Cl' in x)
    names=header.lstrip('#').split();data=numeric_rows(force,len(names));cd=data[-20:,names.index('Cd')];cl=data[-20:,names.index('Cl')]
    drift=max(float(np.ptp(cd)/max(abs(cd.mean()),.001)),float(np.ptp(cl)/max(abs(cl.mean()),.1)))
    q.update(Cd=float(cd.mean()),Cl=float(cl.mean()),forceDrift=drift)
    if q['kind']=='foil':
        # Independent 80-grit Ladson series, no averaging between trip protocols.
        part=ref.read_text().split('zone, t="80 grit"')[1].split('zone,')[0]
        rows=np.array([list(map(float,x.split())) for x in part.splitlines() if x.strip()]);a0=q['alpha'];cl0=np.interp(a0,rows[:,0],rows[:,1]);cd0=np.interp(a0,rows[:,0],rows[:,2])
        ce=abs(q['Cl']-cl0)/max(abs(cl0),.1);de=abs(q['Cd']-cd0)/cd0
        q.update(referenceCl=float(cl0),referenceCd=float(cd0),liftError=float(ce),dragError=float(de),passed=bool(ce<=.1 and de<=.15 and drift<=.02))
    else:
        # Compare local skin friction from wallShearStress and imported face centers.
        import quality24
        mesh=case/'constant/polyMesh';pts=quality24.lists(mesh/'points','points');faces=quality24.lists(mesh/'faces','faces')
        b=re.search(r'\bwall\s*\{([^}]+)\}',(mesh/'boundary').read_text())[1];n=int(re.search(r'nFaces\s+(\d+)',b)[1]);i=int(re.search(r'startFace\s+(\d+)',b)[1])
        x=np.array([pts[f].mean(axis=0)[0] for f in faces[i:i+n]])
        field=(case/'2500/wallShearStress').read_text();w=re.search(r'\bwall\s*\{([^}]+)\}',field)[1];m=re.search(r'nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;',w,re.S);v=np.array([list(map(float,z.split())) for z in re.findall(r'\(([^()]*)\)',m[2])]);assert len(v)==n
        cf=2*np.abs(v[:,0]);d=numeric_rows(ref,9);sel=(d[:,1]>1e6)&(d[:,1]<9e6);truth=d[sel,5];pred=np.interp(d[sel,1]*q['nu'],x[np.argsort(x)],cf[np.argsort(x)]);err=float(np.mean(np.abs(pred-truth)/truth));q.update(skinFrictionMAPE=err,referencePoints=int(sel.sum()),passed=bool(err<=.10 and drift<=.02))
    qpath.write_text(json.dumps(q,indent=2));assert q['passed'],'External benchmark outside declared tolerance'
if __name__=='__main__':
    mode=sys.argv[1];p=Path(sys.argv[2])
    if mode=='prepare':prepare(p,sys.argv[3],sys.argv[4],float(sys.argv[5]),sys.argv[6],Path(sys.argv[7]),Path(sys.argv[8]) if len(sys.argv)>8 else None)
    elif mode=='patch':patch(p)
    else:report(p)

