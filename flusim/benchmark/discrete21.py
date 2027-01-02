"""Preserve exact discrete surface topology instead of forcing STL parametrization."""
import json,sys
from pathlib import Path
import conforming20 as c
import surface20 as s

def generate(case):
    import gmsh
    meta=json.loads((case/'condition.json').read_text()); job=json.loads((case/'job.json').read_text())
    pts,faces=c.box(job['length'],24); names={1:'inlet',2:'outlet',3:'farField'}
    audit={}
    for m,name in enumerate(meta['patches'],4):
        p,f,a=s.read(case/'constant/triSurface'/(name+'.stl'))
        off=len(pts);pts.extend(p);names[m]=name;audit[name]=a
        # Fluid-oriented internal cavity; exterior box retains outward orientation.
        faces.extend(((off+x,off+z,off+y),m) for x,y,z in f)
    c.dump(case/'geometry21.json',audit)
    gmsh.initialize()
    try:
        gmsh.model.add('discrete-boundary-fluid-volume')
        # One discrete triangulated entity owns each patch, no CAD parametrization.
        groups={}
        for m,name in names.items():
            tag=gmsh.model.addDiscreteEntity(2,m);groups[m]=tag
        seen=set()
        for m,tag in groups.items():
            ff=[f for f,k in faces if k==m]
            nodes=sorted({i for f in ff for i in f}-seen);seen.update(nodes)
            if nodes:gmsh.model.mesh.addNodes(2,tag,[i+1 for i in nodes],[x for i in nodes for x in pts[i]])
            gmsh.model.mesh.addElementsByType(tag,2,[],[i+1 for f in ff for i in f])
            gmsh.model.setPhysicalName(2,gmsh.model.addPhysicalGroup(2,[tag],m),names[m])
        geo=gmsh.model.geo
        exterior=geo.addSurfaceLoop([groups[m] for m in (1,2,3)])
        cavities=[geo.addSurfaceLoop([groups[m]]) for m in groups if m>=4]
        volume=geo.addVolume([exterior]+cavities,100)
        geo.synchronize()
        gmsh.model.setPhysicalName(3,gmsh.model.addPhysicalGroup(3,[volume],100),'fluid')
        for k,v in {'Mesh.MeshSizeMin':.006,'Mesh.MeshSizeMax':.38,'Mesh.Algorithm3D':1,'Mesh.Optimize':1,'Mesh.MshFileVersion':2.2,'Mesh.Binary':0,'General.NumThreads':4}.items():gmsh.option.setNumber(k,v)
        gmsh.option.setNumber('Mesh.MeshOnlyEmpty',1)
        gmsh.model.mesh.generate(3)
        types,tags,_=gmsh.model.mesh.getElements(3,volume)
        counts={int(t):len(v) for t,v in zip(types,tags)}
        if set(counts)!={4} or not 0<counts[4]<=4800000:raise ValueError('No valid discrete volume tetra mesh')
        # Audit and optimise the generated volume without remeshing the walls.
        def snapshot():
            ids,coords,_=gmsh.model.mesh.getNodes()
            pp={int(i):tuple(map(float,coords[3*k:3*k+3])) for k,i in enumerate(ids)}
            _,_,nodes=gmsh.model.mesh.getElements(3,volume)
            tt=[tuple(map(int,nodes[0][i:i+4])) for i in range(0,len(nodes[0]),4)]
            bb=[]
            for m,tag in groups.items():
                ty,_,nn=gmsh.model.mesh.getElements(2,tag)
                if set(map(int,ty))!={2}:raise ValueError('Changed surface topology')
                bb.extend((tuple(map(int,nn[0][i:i+3])),m) for i in range(0,len(nn[0]),3))
            return pp,tt,bb
        import fv22,construction22
        p0,t0,b0=snapshot();before=fv22.evaluate(p0,t0)
        # Use built-in relocation; if the boundary or quality regresses,
        # discard candidate and retain the original generated mesh.
        gmsh.model.mesh.optimize('Relocate3D',force=False,niter=5)
        p1,t1,b1=snapshot();after=fv22.evaluate(p1,t1)
        def signature(p,b):return {(m,tuple(sorted(p[i] for i in f))) for f,m in b}
        keys=('facesAbove65','facesAbove70','lowInterpolationWeight','lowVolumeRatio','lowDeterminantProxy')
        valid=signature(p0,b0)==signature(p1,b1) and all(after[k]<=before[k] for k in keys)
        pp,tt,bb=(p1,t1,b1) if valid else (p0,t0,b0)
        pp,tt,rep=construction22.repair_box_corners(pp,tt,bb,include_walls=True)
        final=fv22.evaluate(pp,tt)
        elements=[]
        for v in tt:
            if s.volume(*(pp[i] for i in v))<0:v=(v[0],v[2],v[1],v[3])
            elements.append((4,100,v))
        elements.extend((2,m,v) for v,m in bb)
        if len(tt)>4800000:raise ValueError('Gmsh cell budget exceeded after repair')
        c.msh(case/'alternative.msh',pp,elements,{**{m:(2,n) for m,n in names.items()},100:(3,'fluid')})
        c.dump(case/'tetraPilot.json',dict(tetrahedra=len(tt),groups=groups,optimizationAccepted=valid,initialFV=before,candidateFV=after,finalFV=final,repair=rep,scope='optimized discrete STL topology pilot; no wall layers or CFD qualification'))
    finally:gmsh.finalize()

if __name__=='__main__':generate(Path(sys.argv[1]))
