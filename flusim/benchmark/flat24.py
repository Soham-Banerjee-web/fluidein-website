"""Manufactured prism/hex benchmark. No geometry or CFD qualification."""
import json,sys
from pathlib import Path
from conforming20 import msh

def generate(case,kind,ratio,periodic,n=20,layers=18,first=1.60900435e-5,growth=1.18):
    assert kind in ('prism','hex') and ratio>0 and n>1
    edge=ratio*first
    h=[0.]
    for k in range(layers):h.append(h[-1]+first*growth**k)
    pts={};elem=[]
    def node(i,j,k):return 1+(k*(n+1)+j)*(n+1)+i
    for k,z in enumerate(h):
        for j in range(n+1):
            for i in range(n+1):pts[node(i,j,k)]=(i*edge,j*edge,z)
    for j in range(n):
        for i in range(n):
            q=((i,j),(i+1,j),(i+1,j+1),(i,j+1))
            panels=[q] if kind=='hex' else [(q[0],q[1],q[2]),(q[0],q[2],q[3])]
            for panel in panels:
                for k in range(layers):
                    a=tuple(node(x,y,k) for x,y in panel);b=tuple(node(x,y,k+1) for x,y in panel)
                    elem.append((5 if kind=='hex' else 6,100,a+b))
                    if k==0:elem.append((3 if kind=='hex' else 2,5,a[::-1]))
                    if k==layers-1:elem.append((3 if kind=='hex' else 2,6,b))
                    for m,(x,y) in enumerate(panel):
                        z=(m+1)%len(panel);X,Y=panel[z]
                        tag=1 if x==X==0 else 2 if x==X==n else 3 if y==Y==0 else 4 if y==Y==n else 0
                        if tag:elem.append((3,tag,(a[m],a[z],b[z],b[m])))
    names={1:(2,'xmin'),2:(2,'xmax'),3:(2,'ymin'),4:(2,'ymax'),5:(2,'hull'),6:(2,'top'),100:(3,'fluid')}
    msh(case/'alternative.msh',pts,elem,names)
    m=json.loads((case/'condition.json').read_text());m['patches']=['hull'];(case/'condition.json').write_text(json.dumps(m))
    if periodic:
        # Opposite faces are exact translations with identical subdivisions.
        patches=[]
        for a,b,vec in [('xmin','xmax',(n*edge,0,0)),('xmax','xmin',(-n*edge,0,0)),('ymin','ymax',(0,n*edge,0)),('ymax','ymin',(0,-n*edge,0))]:
            v=' '.join(str(x) for x in vec)
            patches.append(f'{{ name cyclic_{a}; patchInfo {{ type cyclic; neighbourPatch cyclic_{b}; transform translational; separationVector ({v}); }} constructFrom patches; patches ({a}); }}')
        (case/'system/createPatchDict').write_text('FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }\npointSync false;\npatches (\n'+'\n'.join(patches)+'\n);\n')
    return dict(kind=kind,ratio=ratio,periodic=periodic,cells=(1 if kind=='hex' else 2)*n*n*layers,n=n,layers=layers,firstLayerM=first,panelEdgeM=edge,growth=growth,scope='manufactured exact planar layer; no flow qualification')

if __name__=='__main__':
    p=Path(sys.argv[1]);q=generate(p,sys.argv[2],float(sys.argv[3]),sys.argv[4]=='periodic');(p/'flat24.json').write_text(json.dumps(q,indent=2))

