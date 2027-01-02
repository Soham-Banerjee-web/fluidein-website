"""Manufactured exact flat-wall prism fixture for boundary-layer conditioning."""
import sys,math,json
from pathlib import Path
from conforming20 import msh
def generate(case,n=20,layers=18,first=1.60900435e-5,growth=1.18,edge=.012):
    # Independent straight-wall column test: exact planar geometry.
    # Top is an artificial outer boundary, not a full flow domain.
    h=[0.]
    for k in range(layers):h.append(h[-1]+first*growth**k)
    pts={};elem=[]
    def node(i,j,k):return 1+(k*(n+1)+j)*(n+1)+i
    for k,z in enumerate(h):
        for j in range(n+1):
            for i in range(n+1):pts[node(i,j,k)]=(i*edge,j*edge,z)
    for j in range(n):
        for i in range(n):
            tris=[((i,j),(i+1,j),(i+1,j+1)),((i,j),(i+1,j+1),(i,j+1))]
            for tri in tris:
                for k in range(layers):
                    a=tuple(node(x,y,k) for x,y in tri);b=tuple(node(x,y,k+1) for x,y in tri)
                    elem.append((6,100,a+b))
                    if k==0:elem.append((2,4,a[::-1]))
                    if k==layers-1:elem.append((2,3,b))
                    for m in range(3):
                        x,y=tri[m];X,Y=tri[(m+1)%3]
                        if x==X==0:tag=1
                        elif x==X==n:tag=2
                        elif y==Y==0 or y==Y==n:tag=3
                        else:continue
                        elem.append((3,tag,(a[m],a[(m+1)%3],b[(m+1)%3],b[m])))
    msh(case/'alternative.msh',pts,elem,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull'),100:(3,'fluid')})
    m=json.loads((case/'condition.json').read_text());m['patches']=['hull'];(case/'condition.json').write_text(json.dumps(m))
    (case/'flat23.json').write_text(json.dumps(dict(cells=2*n*n*layers,firstLayerM=first,panelEdgeM=edge,layers=layers,growth=growth,scope='manufactured planar prism quality diagnostic; no CFD qualification'),indent=2))
if __name__=='__main__':generate(Path(sys.argv[1]),edge=float(sys.argv[2]) if len(sys.argv)>2 else .012)
