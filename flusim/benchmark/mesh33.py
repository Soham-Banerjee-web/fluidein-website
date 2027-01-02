"""Native OpenFOAM geometry preflight for the neutral survey AUV. No flow solve."""
from pathlib import Path
import json,sys,re,hashlib
import numpy as np
import hull33,body29,section30,overlap32,gap29,opt31,surface20
from gate32 import require
from overset31 import write,seq
PARTS=('hull','part_rudder','part_elevator','part_aileron_port','part_aileron_starboard')
DESIGNS={'standard':(24,72,1.,.35),'dense':(32,96,1.35,.30)}

def columns(x,elem,nr,indices=False):
    h=np.asarray([v for typ,m,v in elem if typ==5],dtype=np.int32).reshape(-1,nr,8)-1
    require(np.array_equal(h[:,:-1,4:],h[:,1:,:4]),'Disconnected radial edges')
    ids=np.concatenate([h[:,:1,:4],h[:,:,4:]],axis=1).transpose(0,2,1).reshape(-1,nr+1)
    nodes,ix,inv=np.unique(ids[:,0],return_index=True,return_inverse=True)
    require(np.array_equal(ids,ids[ix][inv]) and np.array_equal(np.sort(ids[ix].ravel()),np.arange(len(x))),'Shared column mismatch')
    return (ids[ix] if indices else x[ids[ix]]),inv.reshape(-1,4).astype(np.int32)

def control(case,name,nr=10):
    path=case/'condition.json';saved=path.read_bytes()
    try:
        if name=='part_elevator':
            section30.generate_trial(case,16,nr,1.1,name,1.36,.18,smoothCap=True,ridge=True)
            opt31.optimize(case,name,True,quality33=True)
        else:body29.generate_trial(case,24 if name=='part_rudder' else 18,nr,1.2,name)
        x,elem=opt31.read(case)
    finally:path.write_bytes(saved)
    cols,f=columns(x,elem,nr)
    details={}
    if name=='part_rudder':
        cols,details=overlap32.shell('root24',cols,np.zeros(3),lambda xy:gap29.hit(case,'hull',np.zeros(3),np.eye(3),xy,1))
        # After tapering, re-optimise interior nodes against both diagonal
        # splits, with every wall and every donor-fringe point pinned.
        ids,_=columns(x,elem,nr,indices=True)
        fixed=cols[:,[0,-1]].copy()
        x[ids]=cols
        names={1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,name),100:(3,'fluid')}
        opt31.conforming20.msh(case/'alternative.msh',dict(enumerate(x,1)),elem,names)
        opt31.optimize(case,name,False,quality33=True)
        x,elem=opt31.read(case);cols,f=columns(x,elem,nr)
        require(np.array_equal(cols[:,[0,-1]],fixed),'Tapered wall or fringe moved')
    if name in ('part_rudder','part_elevator'):
        details['optimization']=json.loads((case/'optimization31.json').read_text())
    h=np.concatenate(list(hull33.slabs(cols,f)))
    audit=gap29.audit(dict(enumerate(cols.reshape(-1,3),1)),[(5,100,v+1) for v in h])
    require(audit['invalid']==0,'Nonpositive control volume')
    # Radius from the body origin is a penetration test, not the closest-wall distance.
    p,t,_=surface20.read(case/'constant/triSurface/hull.stl')
    a=cols.reshape(-1,3);b=hull33.project(np.asarray(p)[np.asarray(t)],a)
    clear=float(np.min(np.linalg.norm(a,axis=1)-np.linalg.norm(b,axis=1)))
    require(clear>0,'Control crosses solid hull')
    wall=cols[:,0];area=np.cross(wall[f[:,2]]-wall[f[:,0]],wall[f[:,3]]-wall[f[:,1]])*.5
    first=np.einsum('ij,ij->i',area,(cols[:,1]-wall)[f].mean(1))/np.linalg.norm(area,axis=1)
    require(first.min()>0,'Negative first normal spacing')
    return cols,f,dict(cells=len(h),radialLayers=nr,wallFaces=len(f),audit=audit,minRadialClearanceM=clear,
                       firstNormalMm=(np.quantile(first,[0,.05,.5,.95,1])*1000).tolist(),**details)

def topology(f,nr,po=0,co=0):
    """Pair each wall edge before extruding. Orient internal faces from owner to neighbour."""
    e=np.stack([f,np.roll(f,-1,axis=1)],axis=2).reshape(-1,2)
    a,b=np.sort(e.astype(np.int64),axis=1).T
    key=a*(int(f.max())+1)+b
    order=np.argsort(key,kind='stable')
    keys=key[order]
    require(np.all(a!=b) and np.array_equal(keys[::2],keys[1::2]) and np.all(np.diff(keys[::2])>0),'Open or nonmanifold surface')
    l,r=order[::2],order[1::2]
    require(np.array_equal(e[l],e[r,::-1]) and np.all(l//4<r//4),'Reversed or self-paired edge')
    k=np.arange(nr,dtype=np.int32)
    ab=e[l,None,:]*(nr+1)+k[None,:,None]+po
    side=np.concatenate([ab,ab[:,:,::-1]+1],axis=2).reshape(-1,4)
    own=((l//4).astype(np.int32)[:,None]*nr+k).ravel()
    nei=((r//4).astype(np.int32)[:,None]*nr+k).ravel()
    radial=f[:,None,:]*(nr+1)+k[None,1:,None]+po
    base=np.arange(len(f),dtype=np.int32)*nr
    o=(base[:,None]+k[:-1]).ravel()
    owner=np.r_[own,o]+co;neighbour=np.r_[nei,o+1]+co
    faces=np.vstack([side,radial.reshape(-1,4)])
    idx=np.lexsort((neighbour,owner))
    require(len(idx)==len(f)*(3*nr-1) and np.all(owner<neighbour),'Incorrect face count or ownership')
    return (faces[idx],owner[idx],neighbour[idx]),(f[:,::-1]*(nr+1)+po,base+co),(f*(nr+1)+po+nr,base+co+nr-1)

def native(root,blocks,pair=None):
    parts=PARTS if pair is None else ('hull',pair)
    require((pair is None or pair in PARTS[1:]) and tuple(blocks)==parts,'Invalid construction regions')
    path=root/'constant/polyMesh';path.mkdir(parents=True,exist_ok=True)
    grouped={k:[] for k in ('fringe',*parts,'inlet','outlet','farField')}
    po=co=0;internal=[];points=[];ranges={}
    for name,(x,f,q) in blocks.items():
        nr=x.shape[1]-1
        require(x.shape==(int(f.max())+1,nr+1,3) and np.isfinite(x).all() and q['cells']==len(f)*nr,'Invalid coordinates')
        points.append(x.reshape(-1,3))
        rows,inner,outer=topology(f,nr,po,co)
        internal.append(rows);grouped[name].append(inner)
        if name=='hull':
            v=x[:,-1][f];n=np.cross(v[:,2]-v[:,0],v[:,3]-v[:,1])
            c=n[:,0]/np.linalg.norm(n,axis=1)
            for label,sel in [('inlet',c>.55),('outlet',c<-.55),('farField',abs(c)<=.55)]:
                grouped[label].append((outer[0][sel],outer[1][sel]))
        else:grouped['fringe'].append(outer)
        ranges[name]=[co,co+q['cells']];co+=q['cells'];po+=len(points[-1])
    faces,owner,neighbour=map(list,zip(*internal));ni=sum(map(len,faces));start=ni;bounds=[]
    for name,items in grouped.items():
        size=sum(len(t[0]) for t in items)
        require(size>0,'Missing '+name)
        typ='overset' if name=='fringe' else 'wall' if name in PARTS else 'patch'
        bounds.append(f'{name} {{ type {typ}; nFaces {size}; startFace {start}; }}')
        start+=size
        for a,b in items:faces.append(a);owner.append(b)
    require(ni+start==6*co,'Cell to face incidence mismatch')
    def header(name,cls):return 'FoamFile\n{ version 2.0; format ascii; class '+cls+'; object '+name+'; }\n'
    for name,cls,data,fmt in [('points','vectorField',points,'(%.17g %.17g %.17g)'),('faces','faceList',faces,'4(%d %d %d %d)'),('owner','labelList',owner,'%d'),('neighbour','labelList',neighbour,'%d')]:
        with (path/name).open('w') as out:
            out.write(header(name,cls)+str(sum(map(len,data)))+'\n(\n')
            for arr in data:np.savetxt(out,arr,fmt=fmt)
            out.write(')\n')
    write(path/'boundary',seq(bounds),'polyBoundaryMesh')
    zones=[]
    for name,(a,b) in ranges.items():
        if name!='hull':zones.append(name+'Zone { type cellZone; cellLabels List<label> '+seq(range(a,b))+'; }')
    write(path/'cellZones',seq(zones),'regIOobject')
    bc=' '.join(k+' { type '+('overset' if k=='fringe' else 'zeroGradient')+'; value uniform 0; }' for k in grouped)
    write(root/'0/zoneID','dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> '+str(co)+'\n(\n'+
          ''.join((str(i)+'\n')*(b-a) for i,(a,b) in enumerate(ranges.values()))+');\nboundaryField { '+bc+' }','volScalarField')
    write(root/'system/controlDict','application checkMesh; startFrom startTime; startTime 0; stopAt endTime; endTime 0; deltaT 1; writeControl timeStep; writeInterval 1; libs ("liboverset.so");')
    write(root/'system/fvSchemes','ddtSchemes { default Euler; } gradSchemes { default Gauss linear; } divSchemes {default none;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;}')
    write(root/'system/fvSolution','solvers {}')
    return dict(points=po,cells=co,internalFaces=ni,faces=start,ranges=ranges)

def generate(case,root,design):
    root.mkdir(exist_ok=True)
    m=json.loads((case/'condition.json').read_text())
    require(set(m['patches'])==set(PARTS) and np.allclose(m['bodyToWind'],np.eye(3)) and
            all(v==0 for k,v in m['condition'].items() if k.endswith('Deg')),'Only the neutral five-surface benchmark is supported')
    plan=m['mesh']['wallPlan13'];first=60*plan['nu']/plan['frictionVelocity']
    blocks={'hull':hull33.generate(case,*DESIGNS[design],first=first)}
    for name in PARTS[1:]:
        blocks[name]=control(case,name)
        print('REGION33',name,blocks[name][2],flush=True)
    parts={name:q for name,(_,_,q) in blocks.items()}
    for q in parts.values():
        q['estimatedYPlus']=(np.array(q['firstNormalMm'])*.0005*plan['frictionVelocity']/plan['nu']).tolist()
    budget=m['mesh']['cellLimit'];count=sum(q['cells'] for q in parts.values())
    require(count<=budget,'Assembled cell limit exceeded')
    info=dict(design=design,archiveSha256=m['archiveSha256'],condition=m['condition'],regions=parts,cellLimit=budget,
              scope='Neutral geometry. Overlapping mesh connectivity, actual y+ and physical performance unverified.',solverQualified=False)
    import donor33
    info['overlap']=donor33.assess(blocks)
    print('OVERLAP33',info['overlap'],flush=True)
    info.update(native(root,blocks))
    require(info['cells']==count,'Construction count mismatch')
    digest=hashlib.sha256()
    for p in sorted((root/'constant/polyMesh').iterdir()):
        with p.open('rb') as f:
            for chunk in iter(lambda:f.read(1<<20),b''):digest.update(chunk)
    info['meshSha256']=digest.hexdigest()
    (root/'assembly33.json').write_text(json.dumps(info,indent=2,allow_nan=False))
    print('ASSEMBLY33',design,count,budget,parts['hull'],flush=True)

def review(root,pair=None):
    p=root/'assembly33.json';q=json.loads(p.read_text());log=(root/'log.mesh').read_text()
    if pair is not None:
        require(pair in PARTS[1:] and q['design']=='isolated-pair' and tuple(q['regions'])==('hull',pair),'Wrong pair')
    def number(pattern):
        m=re.search(pattern,log,re.M)
        return int(m[1]) if m else None
    ok=('Mesh OK.' in log and re.search(r'(?m)^End\s*$',log) is not None and not re.search(r'Failed \d+ mesh checks|FOAM FATAL',log)
        and number(r'^\s*cells:\s*(\d+)')==q['cells']==number(r'^\s*hexahedra:\s*(\d+)')
        and number(r'Number of regions:\s*(\d+)')==(5 if pair is None else 2))
    q['faceWarnings']=dict(concave=number(r'There are (\d+) faces with concave angles') or 0,
                           warped=number(r'There are (\d+) faces with ratio between projected and actual area') or 0)
    def metric(token):
        hit=re.search(re.escape(token)+r'\s*([+0-9.eE-]+)',log)
        require(hit,'Missing native metric '+token)
        return float(hit[1])
    q['quality']=dict(maxNonOrtho=metric('Mesh non-orthogonality Max:'),maxSkew=metric('Max skewness ='),
                      minDet=metric('Cell determinant (wellposedness) : minimum:'),
                      minWeight=metric('Face interpolation weight : minimum:'),minRatio=metric('Face volume ratio : minimum:'))
    q['nativeMeshOK']=ok
    p.write_text(json.dumps(q,indent=2,allow_nan=False))
    print('ASSEMBLY33','native geometry',ok)
    require(ok,'Native geometry or region count failed')
    require(q['overlap']['complete'],'Geometric overlap incomplete')
    require(not any(q['faceWarnings'].values()),'Unexpected concave or warped faces')
    z=q['quality']
    require(0<=z['maxNonOrtho']<=65 and 0<=z['maxSkew']<=4 and z['minDet']>=.001 and
            z['minWeight']>=.05 and z['minRatio']>=.01,'Strict mesh criteria failed')

if __name__=='__main__':
    if sys.argv[1]=='generate':generate(Path('sweepCase'),Path('vehicle33'),sys.argv[2])
    elif sys.argv[1]=='review':review(Path('vehicle33'))
    else:raise ValueError(sys.argv[1])
