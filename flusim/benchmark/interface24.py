"""Gmsh locked PLC: same prism interface as TetGen, no CAD reparametrisation."""
def generate(case,points,faces,limit):
    import gmsh,os,json,time
    start=time.monotonic()
    gmsh.initialize()
    try:
        gmsh.model.add('locked-prism-interface')
        groups={m:gmsh.model.addDiscreteEntity(2,m) for m in sorted({m for _,m in faces})}
        seen=set()
        for m,tag in groups.items():
            ff=[f if m<4 else f[::-1] for f,k in faces if k==m]
            nodes=sorted({i for f in ff for i in f}-seen);seen.update(nodes)
            if nodes:gmsh.model.mesh.addNodes(2,tag,[i+1 for i in nodes],[x for i in nodes for x in points[i]])
            gmsh.model.mesh.addElementsByType(tag,2,[],[i+1 for f in ff for i in f])
        geo=gmsh.model.geo
        loops=[geo.addSurfaceLoop([groups[m] for m in (1,2,3)])]+[geo.addSurfaceLoop([groups[m]]) for m in groups if m>=4]
        volume=geo.addVolume(loops,100);geo.synchronize()
        for k,v in {'Mesh.Algorithm3D':1,'Mesh.Optimize':1,'Mesh.MeshOnlyEmpty':1,'Mesh.MeshSizeMin':.006,'Mesh.MeshSizeMax':.38,'General.NumThreads':4}.items():gmsh.option.setNumber(k,v)
        variant=os.environ.get('GMSH31','baseline')
        if variant!='baseline':
            alg={'limited':1,'hxt':10}[variant]
            for key,value in {'Mesh.Algorithm3D':alg,'Mesh.MaxIterDelaunay3D':100000,
                              'Mesh.MeshSizeExtendFromBoundary':0,'Mesh.MeshSizeFromPoints':0,
                              'Mesh.MeshSizeFromCurvature':0,'Mesh.Renumber':0,
                              'General.NumThreads':2}.items():gmsh.option.setNumber(key,value)
        core=os.environ.get('GMSH32_CORE')
        if core:
            if core!='bounded-fine' or variant!='limited':raise ValueError('Unsupported Gmsh diagnostic')
            gmsh.option.setNumber('Mesh.MeshSizeMax',.18)
            gmsh.option.setNumber('Mesh.OptimizeThreshold',.45)
        if os.environ.get('GMSH33_FOIL')=='1':
            if not (case/'foil33.json').is_file():raise ValueError('Missing manufactured fixture')
            core='foil33-graded'
            gmsh.option.setNumber('Mesh.MeshSizeMax',.50)
            gmsh.option.setNumber('Mesh.OptimizeThreshold',.33)
            region=gmsh.model.mesh.field.add('Box')
            for key,value in dict(VIn=.011,VOut=.50,XMin=-.03,XMax=1.03,YMin=-.095,YMax=.095,ZMin=-.28,ZMax=.28,Thickness=1.4).items():
                gmsh.model.mesh.field.setNumber(region,key,value)
            gmsh.model.mesh.field.setAsBackgroundMesh(region)
        report={'coreTrial':core,'backend':variant,'inputVertices':len(points),'inputFaces':len(faces),
                'status':'generating','fullVehicle':False}
        def save():
            report['elapsedSeconds']=time.monotonic()-start
            (case/'gmsh31.json').write_text(json.dumps(report,indent=2))
        save()
        gmsh.model.mesh.generate(3)
        if os.environ.get('GMSH33_FOIL')=='1':
            gmsh.model.mesh.optimize('Netgen',niter=3,dimTags=[(3,volume)])
            report['optimiser']='Netgen'
        types,_,nn=gmsh.model.mesh.getElements(3,volume)
        if list(types)!=[4]:raise ValueError('No pure tetra volume')
        ids,coords,_=gmsh.model.mesh.getNodes()
        pp={int(i):tuple(map(float,coords[3*k:3*k+3])) for k,i in enumerate(ids)}
        tt=[tuple(map(int,nn[0][i:i+4])) for i in range(0,len(nn[0]),4)]
        bb=[]
        for m,tag in groups.items():
            ty,_,nn=gmsh.model.mesh.getElements(2,tag)
            if list(ty)!=[2]:raise ValueError('Nontriangular interface')
            bb.extend((tuple(map(int,nn[0][i:i+3])),m) for i in range(0,len(nn[0]),3))
        expected={(m,tuple(sorted(i+1 for i in f))) for f,m in faces}
        actual={(m,tuple(sorted(f))) for f,m in bb}
        moved=sum(i not in pp or max(abs(a-b) for a,b in zip(p,pp[i]))>1e-9 for i,p in enumerate(points,1))
        exact=(expected==actual and len(bb)==len(faces)==len(expected) and moved==0)
        report.update(changedVertices=moved,missingFaces=len(expected-actual),newFaces=len(actual-expected),
                      volumeTets=len(tt),boundaryCount=len(bb),exactBoundary=exact,status='generated')
        save()
        if not exact:raise ValueError('Gmsh changed locked PLC; interface rejected')
        if not tt:raise ValueError('Empty core')
        return pp,tt,bb
    finally:gmsh.finalize()
