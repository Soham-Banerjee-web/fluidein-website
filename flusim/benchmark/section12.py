"""Body-fitted 2D NACA 0012 verification section. One metre chord, one metre span.
NASA TMR sharp trailing edge, incompressible Re=6e6. No fitting of force data.
"""
from pathlib import Path
from math import sin,cos,sqrt,expm1,pi,atan2,radians
import os,json,sys,base64,gzip,re,hashlib
import run,axis,foamcase
GRID={'pilot':(164,94,84),'standard':(216,124,110),'fine':(282,162,144),'finer':(368,205,198)}
def section(case,level):
    root=case/'constant/polyMesh';root.mkdir(parents=True)
    n,w,m=GRID[level]
    mid=w+n;nx=mid*2
    points=[];nodes={};patches={k:[] for k in ('hull','inlet','outlet','sides')}
    internal=[]
    def stream(j):
        return 25*expm1(12.7*j/m)/expm1(12.7)
    def point(i,j):
        a=abs(i-mid);t=min(1,a/n);s=stream(j)
        x=.65*(1-cos(t*pi))/2+.35*t*t
        y=0 if a>=n else .594689181*(.298222773*sqrt(x)-.127125232*x-.357907906*x*x+.291984971*x**3-.105174606*x**4)
        phi=atan2(13*t,(1-t)*(1-.995*t*t))
        offset=28*expm1(6.25*max(0,a-n)/w)/expm1(6.25)
        y+=s*sin(phi)+offset*.024*(-expm1(-s/.0024))
        return x-s*cos(phi)+offset,y*(-1 if i<mid else 1)
    for j in range(m+1):
        for i in range(nx+1):
            if j==0 and i>=mid+n:
                nodes[i,j]=nodes[nx-i,j]
            else:
                x,y=point(i,j);nodes[i,j]=len(points)
                points.extend(foamcase.vector((x,y,z)) for z in [0,1])
    for j in range(m):
        for i in range(nx):
            o=j*nx+i
            vs=[nodes[ii,jj]+k for k in (0,1) for ii,jj in ((i,j),(i+1,j),(i+1,j+1),(i,j+1))]
            def f(seq):return [vs[l] for l in seq]
            if i<nx-1:internal.append((o,o+1,f((1,2,6,5))))
            else:patches['outlet'].append((o,f((1,2,6,5))))
            if i==0:patches['outlet'].append((o,f((0,4,7,3))))
            if j<m-1:internal.append((o,o+nx,f((3,7,6,2))))
            else:patches['inlet'].append((o,f((3,7,6,2))))
            if not j:
                if i<w:internal.append((o,nx-i-1,f((0,1,5,4))))
                elif i<w+2*n:patches['hull'].append((o,f((0,1,5,4))))
            patches['sides'].extend(((o,f((0,3,2,1))),(o,f((4,5,6,7)))))
    internal.sort()
    faces=[(o,v) for o,nb,v in internal];bounds=[]
    for p,rows in patches.items():
        kind={'sides':'empty','hull':'wall'}.get(p,'patch')
        bounds.append(f'{p}\n{{ type {kind}; nFaces {len(rows)}; startFace {len(faces)}; }}')
        faces.extend(rows)
    for name,cls,lines in [('points','vectorField',points),('faces','faceList',['4('+' '.join(map(str,v))+')' for o,v in faces]),('owner','labelList',[str(o) for o,v in faces]),('neighbour','labelList',[str(nb) for _,nb,_ in internal]),('boundary','polyBoundaryMesh',bounds)]:
        axis.poly(root,name,cls,lines)
    return dict(cells=nx*m,firstCell=stream(1),surfaceFaces=2*n,normalCells=m,wakeCells=w)
def prepare(case,grid,degrees,steps):
    meta=section(case,grid)
    U=6.
    job=dict(length=1.,diameter=.12,nu=1e-6,rho=1000)
    foamcase.write_flow(case,job,dict(min=[0,0,0]),U,steps)
    for path in (case/'0').iterdir():
        t=path.read_text()
        t=re.sub(r'    farField [^\n]+','    sides { type empty; }',t)
        if path.name=='U':t=t.replace(foamcase.vector((-U,0,0)),foamcase.vector((U*cos(radians(degrees)),U*sin(radians(degrees)),0)))
        # The upstream arc continues along BOTH sides to the downstream edge.
        # Supply ambient turbulence only for incoming flux, including backflow.
        if path.name in ('k','omega'):
            value=re.search(r'internalField uniform ([^;]+);',t)[1]
            cond='type inletOutlet; inletValue uniform '+value+'; value uniform '+value+';'
            t=re.sub(r'(    (?:inlet|outlet) )\{[^}]+\}',r'\1{ '+cond+' }',t)
        if path.name=='k':t=re.sub(r'hull \{[^}]+\}','hull { type fixedValue; value uniform 1e-10; }',t)
        path.write_text(t.replace('nutkWallFunction','nutLowReWallFunction'))
    # Limit the explicit nonorthogonal diffusion correction in the far wake.
    p=case/'system/fvSchemes'
    # Exclude explicit cross-diffusion corrections in k and omega that drove negative
    # minima in the downstream shear layer. Retain the momentum and pressure terms.
    schemes=p.read_text().replace('limited 0.5','limited 0.1')
    p.write_text(schemes.replace('laplacianSchemes {','laplacianSchemes { "laplacian.*,(k|omega).*" Gauss linear uncorrected;'))
    
    p=case/'system/controlDict';t=p.read_text();t=t[:t.index('    wake\n')]+t[t.index('    wall\n'):]
    p.write_text(t.replace('CofR (0 0 0);','CofR (0.25 0 0);'))
    p=case/'system/fvSolution';t=p.read_text().replace('consistent yes','consistent no').replace('nNonOrthogonalCorrectors 1','nNonOrthogonalCorrectors 0')
    t=t.replace('k 0.6; omega 0.6;','k 0.5; omega 0.5;').replace('smoother GaussSeidel;', 'smoother DICGaussSeidel; nPreSweeps 1; nPostSweeps 2; nCellsInCoarsestLevel 30; maxIter 120;').replace('relTol 0.05;', 'relTol 0.005;',1)
    p.write_text(t.replace('solvers\n{','solvers\n{\n    Phi { solver PCG; preconditioner DIC; tolerance 1e-9; relTol 0; maxIter 6000; }')+'\npotentialFlow { nNonOrthogonalCorrectors 2; }\n')
    (case/'meta.json').write_text(json.dumps(meta))
    print(meta)
def report(case,grid,deg,steps):
    m=json.loads((case/'meta.json').read_text())
    obj=dict(mesh=m,grid=grid,alphaDeg=deg,iterations=steps,reynolds=6e6,accepted=False)
    try:
        c=run.check_mesh((case/'log.checkMesh').read_text(),(case/'constant/polyMesh/boundary').read_text())
        assert c['cells']==m['cells']
        m.update(c)
        post=case/'postProcessing'
        values,h=run.load_vectors(run.monitor(post/'hullForces','force.dat'),steps)
        moments,hm=run.load_vectors(run.monitor(post/'hullForces','moment.dat'),steps)
        a=radians(deg)
        def coeff(f):return [(f[0]*cos(a)+f[1]*sin(a))/18000,(f[1]*cos(a)-f[0]*sin(a))/18000]
        cd,cl=coeff(values[0]);cm=moments[0][2]/18000
        def rel(seq):return (max(seq)-min(seq))/max(1.e-10,abs(sum(seq)/len(seq)))
        obj.update(Cd=cd,Cl=cl,Cm=cm,Cdp=coeff(values[1])[0],Cdf=coeff(values[2])[0],yPlus=run.wall_units(post,steps),CdSpan=rel([coeff(x)[0] for x in h]),ClSpan=rel([coeff(x)[1] for x in h]))
        obj['residuals']=run.solver_quality((case/'log.simpleFoam').read_text(),steps,planar=True)
        assert max(obj['CdSpan'],obj['ClSpan'])<.01 and cd>0,'Forces unsettled'
        obj['accepted']=True
    except Exception as e:
        obj['failure']=str(e)
    print('QUALITY',obj)
    obj['sha256']={p.relative_to(case).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in case.rglob('*') if p.is_file() and ('log.' in p.name or 'postProcessing' in p.parts)}
    payload=base64.b64encode(gzip.compress(json.dumps(obj,allow_nan=False).encode())).decode()
    for a in range(0,len(payload),1400): print('RESULT:'+payload[a:a+1400])
    if not obj['accepted']:sys.exit(1)
if __name__=='__main__':
    (prepare if sys.argv[1]=='make' else report)(Path('section'),os.environ['GRID'],float(os.environ['SPEED']),int(os.environ['STEPS']))
