"""Body-fitted O-grid for verified circular hulls with elliptical end caps.
Only a fixed, zero-incidence hull in axial inflow is axisymmetric.
"""
import math, struct, shutil, re
from pathlib import Path
from foamcase import probes, require, write_flow, vector
from math import pi, cos, sin, sqrt, hypot
from statistics import fmean
ANGLE=math.radians(3)
RADII=[round(.02+.04*i,5) for i in range(12)]
LEVELS={'pilot':.70,'standard':1.04,'fine':1.4,'finer':1.96}

def fit(blob,job):
    """Require complete uniform rings and check every input meridian coordinate."""
    rings={}
    L,D=job['length'],job['diameter']
    B=D/2
    for tri in struct.iter_unpack('<12fH',memoryview(blob)[84:]):
        for i in (3,6,9):
            x,y,z=tri[i:i+3]
            rings.setdefault(x,set()).add((y,z))
    xs=sorted(rings)
    if not 14<=len(xs)<=2000 or any(len(rings[x])!=1 or hypot(*next(iter(rings[x])))>D*1e-6 for x in (xs[0],xs[-1])):return
    rs=[]
    for x in xs[1:-1]:
        pts=rings[x]
        if len(pts)<24:return
        radii=[hypot(*p) for p in pts]
        if max(radii)-min(radii)>D*1e-5:return
        angles=sorted(math.atan2(z,y) for y,z in pts)
        if any(abs(b-a-2*pi/len(pts))>1e-4 for a,b in zip(angles,angles[1:]+[angles[0]+2*pi])):return
        rs.append((x,fmean(radii)))
    barrel=[x for x,r in rs if abs(r-B)<1e-5*D]
    if len(barrel)<2:return
    left,right=barrel[0],barrel[-1]
    a,c=left-xs[0],xs[-1]-right
    if min(a,c,right-left)<B*.5 or max(a,c)>8*B:return
    if min(xs.index(left),len(xs)-1-xs.index(right))<6:return
    err=max(abs((min(0,x-left)/a)**2+(max(0,x-right)/c)**2+(r/B)**2-1) for x,r in rs)
    if err>1e-5:return
    return dict(left=left,right=right,tail=a,nose=c,radius=B,rings=len(xs),maxEllipseResidual=err)

def samples(job,geom):
    return probes(job,geom)+[(-.53*job['length'],r*job['diameter'],0.) for r in RADII]

def poly(root,name,cls,lines):
    header='FoamFile\n{\n version 2.0;\n format ascii;\n class '+cls+';\n location "constant/polyMesh";\n object '+name+';\n}\n'
    (root/name).write_text(header+str(len(lines))+'\n(\n'+'\n'.join(lines)+'\n)\n',encoding='ascii')

def mesh(case,job,shape,mode):
    """Confocal ellipses on the caps and normal lines on the cylinder."""
    root=case/'constant/polyMesh'
    root.mkdir(parents=True)
    scale=LEVELS[mode]
    b=shape['radius']
    L=job['length']
    n,m,k,inner,outer=(round(scale*x) for x in (92,64,60,59,96))
    nx=n+m+k
    def segment(h,t,N,p):
        return [h+(t-h)*math.expm1(p*j/N)/math.expm1(p) for j in range(N)]
    ss=segment(0,.34*b,inner,5.1)+segment(.34*b,5.5*L,outer,5.45)+[5.5*L]
    def angle(u):return pi/2*(.29*u+.71*u**1.55)
    aa=[angle(i/n) for i in range(n+1)]
    cc=[angle(i/k) for i in range(k+1)]
    points=[];nodes={}
    for j,s in enumerate(ss):
        r=b+s
        a=sqrt(shape['tail']**2+s*(2*b+s));c=sqrt(shape['nose']**2+s*(2*b+s))
        for i in range(nx+1):
            if i<n:
                x=shape['left']-a*cos(aa[i]);y=r*sin(aa[i])
            elif i>n+m:
                x=shape['right']+c*cos(cc[nx-i]);y=r*sin(cc[nx-i])
            else:
                x=shape['left']+(shape['right']-shape['left'])*(i-n)/m;y=r
            for side in (0,1):
                if y==0 and side:
                    nodes[i,j,side]=nodes[i,j,0];continue
                nodes[i,j,side]=len(points)
                points.append(vector((x,y*cos(ANGLE/2),y*(2*side-1)*sin(ANGLE/2))))
    patches={'hull':[],'inlet':[],'outlet':[],'farField':[],'wedgeA':[],'wedgeB':[]}
    internal=[];ny=len(ss)-1
    for j in range(ny):
        for i in range(nx):
            verts=[nodes[ii,jj,l] for l in (0,1) for ii,jj in ((i,j),(i+1,j),(i+1,j+1),(i,j+1))]
            owner=j*nx+i
            def face(ids):return list(dict.fromkeys(verts[v] for v in ids))
            if i<nx-1:internal.append((owner,owner+1,face((1,2,6,5))))
            top=face((3,7,6,2))
            if j<ny-1:internal.append((owner,owner+nx,top))
            else:patches['outlet' if i<n else 'farField' if i<n+m else 'inlet'].append((owner,top))
            if j==0:patches['hull'].append((owner,face((0,1,5,4))))
            patches['wedgeA'].append((owner,face((0,3,2,1))))
            patches['wedgeB'].append((owner,face((4,5,6,7))))
    neighbours=[str(nb) for _,nb,_ in internal]
    faces=[(o,v) for o,nb,v in internal]
    bounds=[]
    for name,items in patches.items():
        typ='wall' if name=='hull' else 'wedge' if name.startswith('wedge') else 'patch'
        bounds.append(f'{name}\n{{ type {typ}; nFaces {len(items)}; startFace {len(faces)}; }}')
        faces.extend(items)
    poly(root,'points','vectorField',points)
    poly(root,'faces','faceList',[str(len(v))+'('+' '.join(map(str,v))+')' for o,v in faces])
    poly(root,'owner','labelList',[str(o) for o,v in faces])
    poly(root,'neighbour','labelList',neighbours)
    poly(root,'boundary','polyBoundaryMesh',bounds)
    return dict(resolution=mode,axisymmetric=True,method='confocal body-fitted wedge',angleDeg=math.degrees(ANGLE),
                axialCells=nx,normalCells=ny,firstBarrelCell=ss[1],targetSurfaceCell=(shape['right']-shape['left'])/m,
                predictedCells=nx*ny,cellLimit=400000,meridian=shape)

def prepare(case,job,geom,speed,steps):
    write_flow(case,job,geom,speed,steps)
    for p in (case/'0').iterdir():
        s=p.read_text().replace('boundaryField\n{','boundaryField\n{\n    wedgeA { type wedge; }\n    wedgeB { type wedge; }')
        s=s.replace('type nutkWallFunction;', 'type nutLowReWallFunction;')
        s=s.replace('type kqRWallFunction; value uniform ', 'type fixedValue; value uniform 1e-10; // ')
        s=re.sub(r'type fixedValue; value uniform 1e-10; // [^}]*}', 'type fixedValue; value uniform 1e-10; }',s)
        p.write_text(s)
    path=case/'system/controlDict'
    # Keep centerline samples strictly inside the first wedge cell.
    loc=[(x,max(hypot(y,z),1e-5*job['diameter']),0) for x,y,z in samples(job,geom)]
    s=path.read_text()
    s=s[:s.index('probeLocations')]+'probeLocations\n        (\n        '+'\n        '.join(map(vector,loc))+'\n        '+s[s.index(');',s.index('probeLocations')):]
    path.write_text(s)
    path=case/'system/fvSolution'
    s=path.read_text().replace('consistent yes','consistent no').replace('nNonOrthogonalCorrectors 1','nNonOrthogonalCorrectors 0')
    s=s.replace('smoother GaussSeidel;', 'smoother DICGaussSeidel; nPreSweeps 1; nPostSweeps 2; nCellsInCoarsestLevel 30; maxIter 80;')
    s=s.replace('relTol 0.05;', 'relTol 0.002;',1).replace('maxIter 80;', 'maxIter 120;')
    s=s.replace('p 0.3;', 'p 0.24;').replace('U 0.7; k 0.6; omega 0.6;', 'U 0.65; k 0.56; omega 0.56;')
    s=s.replace('solvers\n{','solvers\n{\n    Phi { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; maxIter 8000; }')
    s+='\npotentialFlow { nNonOrthogonalCorrectors 3; }\n'
    path.write_text(s)


def drag_gci(levels):
    """Conditional three-level drag GCI for meridional grids with unequal ratios."""
    require(len(levels)==3,'Three complete wedge levels are required')
    require(all(x['speeds']==levels[0]['speeds'] and len(x['dragN'])==len(x['speeds']) for x in levels),'Mismatched speed lists')
    require(0<levels[0]['cells']<levels[1]['cells']<levels[2]['cells'],'Expected increasing counts')
    h=[sqrt(levels[-1]['cells']/x['cells']) for x in levels]
    def y(p):return (h[0]**p-h[1]**p)/(h[1]**p-1)
    result=[]
    for i,v in enumerate(levels[0]['speeds']):
        a,b,c=(x['dragN'][i] for x in levels)
        require(min(a,b,c)>0,'Nonpositive drag')
        item={'speed':v,'apparentOrder':None,'fineGCI':None,'pass':False}
        result.append(item)
        if (a-b)*(b-c)<=0:continue
        r=(a-b)/(b-c)
        lo,hi=.01,10.
        if not y(lo)<r<y(hi):continue
        for _ in range(60):
            p=(lo+hi)/2
            if y(p)<r:lo=p
            else:hi=p
        frac=1.25*abs((c-b)/c)/(h[1]**p-1)
        item.update(apparentOrder=p,fineGCI=frac,**{'pass':frac<=.05})
    return result
