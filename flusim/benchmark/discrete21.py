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
        gmsh.write(str(case/'alternative.msh'))
        c.dump(case/'tetraPilot.json',dict(tetrahedra=counts[4],groups=groups,scope='discrete STL topology pilot; no wall layers or CFD qualification'))
    finally:gmsh.finalize()

if __name__=='__main__':generate(Path(sys.argv[1]))
