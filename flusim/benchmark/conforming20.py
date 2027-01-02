"""Conforming PLC tetra/prism alternative, with exact interface matching and strict import audit."""
import json,math,re,subprocess,sys,hashlib,os
from pathlib import Path
from collections import Counter
import surface20 as s

GRIDS={'standard':(0,.05,24),'fine':(1,.018,32),'finer':(2,.006,44)}
def need(q,msg):
    if not q:raise ValueError(msg)
def dump(p,q):p.write_text(json.dumps(q,indent=2,allow_nan=False)+'\n')
def msh(path,pts,elements,names):
    with path.open('w',encoding='ascii') as f:
        f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n'+str(len(names))+'\n')
        for i,(dim,name) in names.items():f.write(f'{dim} {i} "{name}"\n')
        f.write('$EndPhysicalNames\n$Nodes\n'+str(len(pts))+'\n')
        for i,p in pts.items():f.write(str(i)+' '+' '.join(format(x,'.17g') for x in p)+'\n')
        f.write('$EndNodes\n$Elements\n'+str(len(elements))+'\n')
        for j,(typ,tag,v) in enumerate(elements,1):f.write(f'{j} {typ} 2 {tag} {tag} '+' '.join(map(str,v))+'\n')
        f.write('$EndElements\n')

def box(L,n):
    # Conforming farfield triangulation with identical shared-edge nodes.
    axes=[[-6.5*L+9*L*i/n for i in range(n+1)],[-2*L+4*L*i/n for i in range(n+1)],[-2*L+4*L*i/n for i in range(n+1)]]
    pts=[];idx={};faces=[]
    def node(a):
        if a not in idx:idx[a]=len(pts);pts.append(tuple(axes[k][a[k]] for k in range(3)))
        return idx[a]
    for dim in range(3):
        u,v=(dim+1)%3,(dim+2)%3
        for side in (0,n):
            marker=1 if dim==0 and side==n else 2 if dim==0 else 3
            def p(i,j):
                a=[0]*3;a[dim]=side;a[u]=i;a[v]=j;return node(tuple(a))
            for i in range(n):
                for j in range(n):
                    a,b,c,d=p(i,j),p(i+1,j),p(i+1,j+1),p(i,j+1)
                    for f in [(a,b,c),(a,c,d)]:faces.append((f if side else (f[0],f[2],f[1]),marker))
    return pts,faces

def prepare(case,mode,grid):
    meta=json.loads((case/'condition.json').read_text());job=json.loads((case/'job.json').read_text())
    names=meta['patches']; tri=case/'constant/triSurface'
    levels,limit,n=GRIDS[grid]
    pts,facets=box(job['length'],n);holes=[];shells={};diagnostics={}
    for marker,name in enumerate(names,4):
        p,f,repair=s.read(tri/(name+'.stl'))
        if mode=='hybrid':
            import remesh22
            target=(.022 if name=='hull' else .012)/2**(.5*levels)
            if os.environ.get('MESH25_METRIC')=='1':
                import metric25
                first=meta['mesh']['wallPlan13']['patches'][name]['firstLayerM']
                plan=metric25.size(p,f,first,target,int(.85*meta['mesh']['cellLimit']))
                dump(case/('metric25-'+name+'.json'),plan)
                need(plan['feasible'],'Fixed geometry wall-resolved metric exceeds prism budget; no geometry rescaling')
                target=plan['targetM']
            if os.environ.get('GMSH33_FOIL')=='1':
                need(meta.get('fixtureOnly')=='foil' and (case/'foil33.json').is_file(),'Missing foil reconstruction')
                normal=s.normals(p,f)
                repair['surfaceRemesh']=json.loads((case/'foil33.json').read_text())
            else:
                p,f,r,normal=remesh22.remesh(p,f,target,normals=s.normals(p,f));repair['surfaceRemesh']=r
        else:p,f=s.subdivide(p,f,levels)
        holes.append(s.seed(p,f))
        q=meta['mesh']['wallPlan13']['patches'][name]
        first=q['firstLayerM'];growth=1.18
        # Grow progressively into the core rather than ending after ten tiny layers.
        # Keep first height fixed and maintain a quarter-gap clearance budget.
        cap=.25*q['minimumGapM'] if q.get('minimumGapM') else .005
        if os.environ.get('GMSH33_FOIL')=='1' and meta.get('fixtureOnly')=='foil':cap=.025
        target=min(q.get('localCellM',.003)*.22,cap/7)
        layers=10
        while layers<18 and first*growth**(layers-1)<target and first*(growth**(layers+1)-1)/(growth-1)<=cap:
            layers+=1
        heights=[0.]
        for k in range(layers):heights.append(heights[-1]+first*growth**k)
        if mode=='tetra':heights=[0.]
        need(heights[-1]<=.25*q['minimumGapM'] if q.get('minimumGapM') else True,'Layer stack consumes clearance')
        if mode=='tetra':normal=[(0.,0.,0.) for _ in p]
        columns=None;layer_audit={}
        if mode=='hybrid':
            import layer23,numpy as np
            if os.environ.get('MESH25_METRIC')=='1':
                import metric25
                coords,hh,layer_audit=metric25.layers(p,f,normal,first,layers,cap,growth)
            else:coords,hh,layer_audit=layer23.construct(p,f,normal,first,layers,cap,growth)
            layers=len(coords)-1
            heights=hh.mean(axis=1).tolist()
            columns=coords.tolist()
            shell=[tuple(x) for x in columns[-1]]
        else:shell=[s.add(x,s.mul(v,heights[-1])) for x,v in zip(p,normal)]
        off=len(pts);pts+=shell
        facets.extend((tuple(off+i for i in face),marker) for face in f)
        shells[name]=(marker,off,p,f,normal,heights,columns)
        maxedge=max(s.norm(s.sub(p[a],p[b])) for face in f for a,b in zip(face,face[1:]+face[:1]))
        projection=[]
        if mode=='hybrid':
            for face in f:
                a,b,c=(p[j] for j in face)
                n=s.unit(s.cross(s.sub(b,a),s.sub(c,a)))
                projection.append(sum(s.dot(normal[j],n) for j in face)/3)
        diagnostics[name]=dict(repair=repair,layerConditioning=layer_audit,faces=len(f),maxEdgeM=maxedge,layers=len(heights)-1,
            stackM=heights[-1],firstLayerM=first,growth=growth,transitionTargetM=target,outerLayerM=(heights[-1]-heights[-2]) if mode=='hybrid' else 0.,
            projectedMeanStackM=heights[-1]*sum(projection)/len(projection) if projection else 0.,
            projectedMinFirstLayerM=first*min(projection) if projection else 0.,
            projectedCoverageFraction=sum(x>=.15 for x in projection)/len(projection) if projection else 0.)
    if mode=='hybrid':need(sum(x['faces']*x['layers'] for x in diagnostics.values())<.85*meta['mesh']['cellLimit'],'Prism construction leaves insufficient core-cell budget')
    return meta,pts,facets,holes,shells,diagnostics,limit

def poly(path,pts,facets,holes):
    with path.open('w',encoding='ascii') as f:
        f.write(f'{len(pts)} 3 0 0\n')
        for i,p in enumerate(pts,1):f.write(f'{i} '+' '.join(format(x,'.17g') for x in p)+'\n')
        f.write(f'{len(facets)} 1\n')
        for face,marker in facets:f.write(f'1 0 {marker}\n3 '+' '.join(str(i+1) for i in face)+'\n')
        f.write(str(len(holes))+'\n')
        for i,p in enumerate(holes,1):f.write(f'{i} '+' '.join(format(x,'.17g') for x in p)+'\n')
        f.write('0\n')
def records(path):
    with path.open() as f:
        for line in f:
            a=line.split('#',1)[0].split()
            if a:yield a
def readmesh(case):
    r=records(case/'plc.1.node');h=next(r);need(int(h[1])==3,'Wrong node dimension')
    pts={int(a[0]):tuple(map(float,a[1:4])) for a in r};need(len(pts)==int(h[0]),'Invalid node count')
    r=records(case/'plc.1.ele');h=next(r);need(int(h[1])==4,'Nonlinear tetrahedra')
    tet=[tuple(map(int,a[1:5])) for a in r];need(len(tet)==int(h[0]),'Invalid tetra count')
    r=records(case/'plc.1.face');h=next(r);need(int(h[1])==1,'Missing boundary marker')
    face=[(tuple(map(int,a[1:4])),int(a[4])) for a in r];need(len(face)==int(h[0]),'Invalid face count')
    return pts,tet,face

def generate(case,mode,grid):
    need(mode in ('tetra','hybrid'),'Unknown method')
    meta,p,faces,holes,shells,rows,limit=prepare(case,mode,grid)
    poly(case/'plc.poly',p,faces,holes)
    dump(case/'geometry20.json',rows)
    # -Y on hybrid preserves every prism/tetra interface node and triangle.
    opts=['-p','-q1.4/10','-a'+str(limit),'-S1500000']
    if mode=='hybrid':opts.append('-YY' if os.environ.get('MESH26_DOUBLEY')=='1' else '-Y')
    if os.environ.get('MESH25_NOOPT')=='1':opts.append('-O0/0')
    backend=os.environ.get('MESH24_BACKEND','tetgen')
    dump(case/'mesher25.json',dict(backend=backend,tetgenOptions=opts,metricEnabled=os.environ.get('MESH25_METRIC')=='1',internalOptimizationDisabled=os.environ.get('MESH25_NOOPT')=='1'))
    if backend=='gmsh':
        import interface24
        pts,tet,boundary=interface24.generate(case,p,faces,limit)
    elif backend=='tetgen':
        with (case/'log.tetgen27').open('w') as log:
            rc=subprocess.run([os.environ.get('MESH24_TETGEN','tetgen'),*opts,'plc.poly'],cwd=case,stdout=log,stderr=subprocess.STDOUT,timeout=1800)
        need(rc.returncode==0,'TetGen returned '+str(rc.returncode)+'; inspect log.tetgen27')
        need('Unknown switch' not in (case/'log.tetgen27').read_text(errors='replace'),'TetGen rejected a switch')
        pts,tet,boundary=readmesh(case)
    else:raise ValueError('Unknown constrained backend')
    dump(case/'interface24.json',dict(backend=backend,coreTetrahedra=len(tet),scope='core generated; exact interface and imported gates still required'))
    if os.environ.get('MESH26_REPAIR')=='1':
        if mode=='hybrid':
            import interface26
            try:
                pts,tet,boundary,p,faces,shells,ia=interface26.reconcile(pts,tet,boundary,p,faces,shells,rows)
            except Exception as e:
                dump(case/'interface26.json',dict(exactRefinedInterface=False,error=str(e)))
                raise
            dump(case/'interface26.json',ia)
            dump(case/'geometry20.json',rows)
        import topology27
        declared=[(tuple(i+1 for i in f),m) for f,m in faces]
        tet,boundary=topology27.reconcile(pts,tet,boundary,declared,case/'topology27.json')
        import cavity26
        pts,tet,ca=cavity26.repair(pts,tet,boundary)
        dump(case/'cavity26.json',ca)
        need(ca['unresolved']==0 and ca['boundaryPreserved'],'Unresolved degenerate cavity; refuse mesh')
    import optimize21
    import construction22
    import fv22
    before_opt=fv22.evaluate(pts,tet)
    candidate,t_candidate,opt=optimize21.improve(pts,tet,boundary)
    after_opt=fv22.evaluate(candidate,t_candidate)
    keys=('facesAbove65','facesAbove70','lowInterpolationWeight','lowVolumeRatio','lowDeterminantProxy')
    accepted=all(after_opt[k]<=before_opt[k] for k in keys)
    if accepted:pts,tet=candidate,t_candidate
    opt.update(fvBefore=before_opt,fvCandidate=after_opt,fvAccepted=accepted)
    dump(case/'optimization21.json',opt)
    before=after_opt if accepted else before_opt
    if os.environ.get('MESH26_REPAIR')=='1':
        pts,tet,post=cavity26.repair(pts,tet,boundary)
        dump(case/'cavity26-post.json',post)
        need(post['unresolved']==0 and post['boundaryPreserved'],'Post-optimizer degenerate cavity')
    pts,tet,repair=construction22.repair_box_corners(pts,tet,boundary,include_walls=(mode=='tetra' or os.environ.get('GMSH33_FOIL')=='1'))
    repair['fvProxyBefore']=before;repair['fvProxyAfter']=fv22.evaluate(pts,tet)
    dump(case/'construction22.json',repair)
    if mode=='hybrid' and os.environ.get('MESH25_TRANSITION')=='1':
        import transition25
        proposed,tr=transition25.improve(pts,tet,boundary,shells)
        base=fv22.evaluate(pts,tet);trial=fv22.evaluate(proposed,tet)
        good=all(trial[k]<=base[k] for k in keys)
        if good:pts=proposed
        tr.update(accepted=good,coreProxyBefore=base,coreProxyAfter=trial)
        dump(case/'transition25.json',tr)
    if os.environ.get('MESH26_REPAIR')=='1':
        tet,boundary=topology27.reconcile(pts,tet,boundary,declared,case/'topology27-final.json')
    names={1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),100:(3,'fluid')}
    names.update({marker:(2,name) for name,(marker,*_) in shells.items()})
    elems=[]
    for t in tet:
        need(len(set(t))==4 and all(k in pts for k in t),'Invalid tetra')
        v=s.volume(*(pts[i] for i in t));need(abs(v)>1e-20,'Zero volume tetra')
        elems.append((4,100,t if v>0 else (t[0],t[2],t[1],t[3])))
    positive=[(f,m) for f,m in boundary if m!=0]
    need(all(m in names and m!=100 for f,m in positive),'Unknown boundary tag')
    if os.environ.get('GMSH32_SPLIT')=='1':
        # Export exactly the post-repair core, before any new prism nodes.
        # This diagnostic has an offset inner surface, never a vehicle wall.
        need(backend=='gmsh' and mode=='hybrid' and meta.get('fixtureOnly')=='foil',
             'Core comparison is restricted to the synthetic foil')
        used={i for _,_,face in elems for i in face}
        need(all(i in used for f,_ in positive for i in f),'Detached core boundary')
        msh(case/'core32.msh',{i:pts[i] for i in sorted(used)},
            elems+[(2,m,f) for f,m in positive],names)
        dump(case/'split32.json',dict(coreTets=len(elems),interfaceFaces=sum(m>=4 for f,m in positive),
             sha256=hashlib.sha256((case/'core32.msh').read_bytes()).hexdigest(),
             fullVehicle=False,scope='Isolated tetra core from the same hybrid construction'))
    if mode=='tetra':
        elems.extend((2,m,f) for f,m in positive)
    else:
        expected={tuple(sorted(i+1 for i in f)) for f,m in faces if m>=4}
        actual={tuple(sorted(f)) for f,m in positive if m>=4}
        need(expected==actual,'Mesher changed prism interface; reject hybrid')
        for i,v in enumerate(p,1):need(i in pts and s.norm(s.sub(v,pts[i]))<1e-9,'Mesher renumbered/modified interface')
        elems.extend((2,m,f) for f,m in positive if m<4)
        nid=max(pts)+1
        for name,(marker,off,p0,f,normals,h,columns) in shells.items():
            lev=[]
            for coordinates in columns[:-1]:
                ids=[]
                for x in coordinates:
                    pts[nid]=tuple(x);ids.append(nid);nid+=1
                lev.append(ids)
            lev.append([off+i+1 for i in range(len(p0))])
            for face in f:
                elems.append((2,marker,tuple(lev[0][i] for i in face)))
                for a,b in zip(lev,lev[1:]):
                    elems.append((6,100,tuple(a[i] for i in face)+tuple(b[i] for i in face)))
    ct=Counter(t for t,_,_ in elems);need(ct[4]+ct[6]<=meta['mesh']['cellLimit'],'Cell budget exceeded')
    need(all(any(m==k for t,m,_ in elems if t==2) for k in names if k!=100),'Missing named boundary')
    msh(case/'alternative.msh',pts,elems,names)
    dump(case/'hybrid20.json',dict(mode=mode,tetrahedra=ct[4],prisms=ct[6],walls=rows,geometryMoved=False,
                  meshFileSha256=hashlib.sha256((case/'alternative.msh').read_bytes()).hexdigest(),
                  scope='topology and prism construction; no CFD qualification until strict imported gates pass'))
    if mode=='hybrid':
        mesh=meta['mesh'];plan=mesh['wallPlan13']['patches']
        for name,row in rows.items():
            plan[name].update(layers=row['layers'],growth=row['growth'],stackM=row['stackM'],
                              lastLayerM=row['outerLayerM'])
            mesh['patchTargets'][name]['cell']=row['maxEdgeM']
        mesh['wallPlan13']['requestedLayers']=max(row['layers'] for row in rows.values())
        meta.update(meshFamily='hybrid20',retryProfile='tetgen-prism20',numerics='conforming tetra-prism; steady SST; existing projected initialization')
        mesh['meshFamily']='hybrid20'
        dump(case/'condition.json',meta)

def patch(case):
    meta=json.loads((case/'condition.json').read_text());p=case/'constant/polyMesh/boundary'
    text=p.read_text()
    for name in meta['patches']:
        pat=r'(\b'+re.escape(name)+r'\s*\{[^}]*?\btype\s+)\w+(\s*;)'
        text,n=re.subn(pat,lambda m:m[1]+'wall'+m[2],text);need(n==1,'Missing boundary '+name)
    p.write_text(text)
def mesh_digest(case):
    sha=hashlib.sha256()
    for x in ('points','faces','owner','neighbour','boundary'):
        with (case/'constant/polyMesh'/x).open('rb') as f:
            for b in iter(lambda:f.read(1048576),b''):sha.update(b)
    return sha.hexdigest()
def seal(case):
    import run,sweep
    q=json.loads((case/'hybrid20.json').read_text());meta=json.loads((case/'condition.json').read_text())
    log=(case/'log.checkMesh').read_text();boundary=(case/'constant/polyMesh/boundary').read_text()
    m=sweep.mesh_quality(log,boundary,meta)
    need(m['maxNonOrtho']<=65 and m['maxSkew']<=4,'Imported mesh exceeds strict metrics')
    need(m['cells']==q['tetrahedra']+q['prisms'],'Imported cell count mismatch')
    expected=set(meta['patches'])|{'inlet','outlet','farField'}
    counts={k:int(n) for k,n in re.findall(r'(?m)^\s*(\w+)\s*\{[^}]*?\bnFaces\s+(\d+)\s*;',boundary,re.S)}
    need(expected<=counts.keys() and all(counts[k]>0 for k in expected) and not any(v for k,v in counts.items() if k not in expected),'Unexpected boundary')
    if q['mode']=='hybrid':
        need(q['prisms']==sum(x['faces']*x['layers'] for x in q['walls'].values()),'Incomplete prism stacks')
        need(all(x['projectedCoverageFraction']>=.99 for x in q['walls'].values()),'Less than 99% projected first-layer coverage')
        need(all(counts[k]==x['faces'] and x['layers']>=10 and .75*x['stackM']<=x['projectedMeanStackM']<=1.15*x['stackM'] for k,x in q['walls'].items()),'Wall face/layer or projected thickness mismatch')
        # OpenFOAM's imported cell topology must corroborate construction.
        hit=re.search(r'(?m)^\s*prisms:\s*(\d+)',log)
        need(hit and int(hit[1])==q['prisms'],'OpenFOAM prism classification differs')
    q.update(strictTopologyPassed=True,meshSha256=mesh_digest(case),patchFaces=m['patchFaces'])
    dump(case/'hybrid20.json',q)
    print('ADAPT20 topology qualified',q['mode'],m['cells'])
if __name__=='__main__':
    action=sys.argv[1];case=Path(sys.argv[2])
    if action=='generate':generate(case,sys.argv[3],sys.argv[4])
    elif action=='patch':patch(case)
    elif action=='seal':seal(case)
    else:raise ValueError(action)
