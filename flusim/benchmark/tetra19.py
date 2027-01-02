"""Independent conforming tetrahedral topology experiment, not a CFD-qualified mesh."""
import sys,math,struct,json,re
from pathlib import Path

def stl_vertices(path):
    raw=path.read_bytes()
    n=struct.unpack_from('<I',raw,80)[0]
    if len(raw)!=84+50*n:raise ValueError('Expected binary STL')
    return {tuple(round(x,7) for x in v[3+3*i:6+3*i])
            for v in struct.iter_unpack('<12fH',raw[84:]) for i in range(3)}

def component_for(coords, originals):
    pts={tuple(round(float(x),7) for x in coords[i:i+3]) for i in range(0,len(coords),3)}
    if not pts:raise ValueError('Empty classified surface')
    counts=sorted(((len(pts&vs),name) for name,vs in originals.items()),reverse=True)
    if counts[0][0]!=len(pts) or (len(counts)>1 and counts[0][0]==counts[1][0]):
        raise ValueError('Ambiguous STL component mapping')
    return counts[0][1]

def generate(case):
    import gmsh
    meta=json.loads((case/'condition.json').read_text())
    job=json.loads((case/'job.json').read_text())
    names=meta['patches']; tri=case/'repaired' if (case/'repaired').is_dir() else case/'constant/triSurface'
    originals={name:stl_vertices(tri/(name+'.stl')) for name in names}
    gmsh.initialize()
    try:
        gmsh.model.add('public-tetra-pilot')
        for name in names:gmsh.merge(str(tri/(name+'.stl')))
        gmsh.model.mesh.removeDuplicateNodes()
        gmsh.model.mesh.classifySurfaces(math.radians(30),True,True,math.pi)
        groups={name:[] for name in names}
        for _,tag in gmsh.model.getEntities(2):
            _,coords,_=gmsh.model.mesh.getNodes(2,tag,includeBoundary=True)
            groups[component_for(coords,originals)].append(tag)
        if any(not v for v in groups.values()):raise ValueError('Missing solid surface')
        gmsh.model.mesh.createGeometry()
        g=gmsh.model.geo
        L=job['length'];low,high,rad=-6.5*L,2.5*L,2*L
        xyz=[(x,y,z) for z in (-rad,rad) for x,y in ((low,-rad),(high,-rad),(high,rad),(low,rad))]
        p=[g.addPoint(*v,.4) for v in xyz]
        edges={}
        def edge(i,j):
            if (j,i) in edges:return -edges[j,i]
            if (i,j) not in edges:edges[i,j]=g.addLine(p[i],p[j])
            return edges[i,j]
        outer=[];bound={'inlet':[],'outlet':[],'farField':[]}
        # Exterior-oriented box faces; same patch identity and extent as blockMesh.
        for name,ids in [('farField',(0,3,2,1)),('farField',(4,5,6,7)),
                         ('inlet',(1,2,6,5)),('outlet',(0,4,7,3)),
                         ('farField',(0,1,5,4)),('farField',(3,7,6,2))]:
            loop=g.addCurveLoop([edge(i,j) for i,j in zip(ids,ids[1:]+ids[:1])])
            tag=g.addPlaneSurface([loop]);outer.append(tag);bound[name].append(tag)
        loops=[g.addSurfaceLoop(outer)]+[g.addSurfaceLoop(tags) for tags in groups.values()]
        volume=g.addVolume(loops);g.synchronize()
        for name,tags in {**groups,**bound}.items():
            tag=gmsh.model.addPhysicalGroup(2,tags);gmsh.model.setPhysicalName(2,tag,name)
        tag=gmsh.model.addPhysicalGroup(3,[volume]);gmsh.model.setPhysicalName(3,tag,'fluid')
        f=gmsh.model.mesh.field
        box=f.add('Box')
        for k,v in {'VIn':.018,'VOut':.38,'XMin':-1.3,'XMax':1.3,
                    'YMin':-.42,'YMax':.42,'ZMin':-.42,'ZMax':.42,'Thickness':.5}.items():
            f.setNumber(box,k,v)
        f.setAsBackgroundMesh(box)
        for k,v in {'Mesh.MeshSizeMin':.006,'Mesh.MeshSizeMax':.38,
                    'Mesh.MeshSizeFromPoints':0,'Mesh.MeshSizeExtendFromBoundary':0,
                    'Mesh.Algorithm3D':1,'Mesh.Optimize':1,'Mesh.MshFileVersion':2.2,'Mesh.Binary':0,
                    'General.NumThreads':4}.items():gmsh.option.setNumber(k,v)
        gmsh.model.mesh.generate(3)
        types,tags,_=gmsh.model.mesh.getElements(3,volume)
        counts={int(t):len(v) for t,v in zip(types,tags)}
        if set(counts)!={4} or not 0<counts[4]<=4800000:raise ValueError('Unexpected tetra mesh topology or budget')
        gmsh.write(str(case/'alternative.msh'))
        (case/'tetraPilot.json').write_text(json.dumps(dict(tetrahedra=counts[4],groups=groups,scope='topology only; no boundary layers or CFD qualification'),indent=2))
    finally:gmsh.finalize()
def check_patches(case):
    meta=json.loads((case/'condition.json').read_text())
    text=(case/'constant/polyMesh/boundary').read_text()
    counts={m[1]:int(m[2]) for m in re.finditer(r'(?m)^\s*(\w+)\s*\{[^}]*?\bnFaces\s+(\d+)\s*;',text,re.S)}
    expected=set(meta['patches'])|{'inlet','outlet','farField'}
    if not expected<=counts.keys() or any(counts[k]<=0 for k in expected) or any(v for k,v in counts.items() if k not in expected):
        raise ValueError('Missing or unexpected fluid boundary patches: '+str(counts))
    q=json.loads((case/'tetraPilot.json').read_text());q['boundaryFaces']=counts
    q['strictTopologyPassed']=True
    (case/'tetraPilot.json').write_text(json.dumps(q,indent=2))
if __name__=='__main__':
    if len(sys.argv)>2 and sys.argv[2]=='check':check_patches(Path(sys.argv[1]))
    else:generate(Path(sys.argv[1]))

