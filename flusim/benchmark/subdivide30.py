"""Fixed geometry subdivision experiment. Never an STL conformity certificate."""
from pathlib import Path
import numpy as np,sys,json
from itertools import product
import junction30,probe30,gap29,conforming20
def refine(case,r):
    if r not in (2,3):raise ValueError('Only two fixed topology refinements supported')
    junction30.trial(case,6)
    src=(case/'alternative.msh').read_text()
    p=np.array([list(map(float,l.split()[1:])) for l in src.split('$Nodes\n')[1].split('$EndNodes')[0].splitlines()[1:]])
    pts={};ids={};elem=[]
    for line in src.split('$Elements\n')[1].split('$EndElements')[0].splitlines()[1:]:
        v=list(map(int,line.split()));kind,tag=v[1],v[3];corners=v[5:]
        z=r if kind==5 else 0
        def stencil(i,j,k):
            base=((r-i)*(r-j),i*(r-j),i*j,(r-i)*j)
            return tuple(t*w for t in (r-k,k) for w in base)
        local={}
        for u in product(range(r+1),range(r+1),range(z+1)):
            token=tuple(sorted((a,b) for a,b in zip(corners,stencil(*u)) if b))
            if token not in ids:
                ids[token]=len(pts)+1
                pts[ids[token]]=sum(b*p[a-1] for a,b in token)/r**3
            local[u]=ids[token]
        for i,j,k in product(range(r),range(r),range(max(z,1))):
            nodes=tuple(local[i+a,j+b,k+c] for c in range(2 if z else 1) for a,b in ((0,0),(1,0),(1,1),(0,1)))
            elem.append((kind,tag,nodes))
    audit=gap29.audit(pts,elem)
    report=dict(subdivisions=r,volume=audit,proxy=probe30.score(pts,elem),fullVehicle=False,stlQualified=False,scope='trilinear subdivision of coarse block with fixed wall interpolation')
    (case/'subdivision30.json').write_text(json.dumps(report,indent=2))
    if audit['invalid']:raise ValueError('Subdivision inverted')
    conforming20.msh(case/'alternative.msh',pts,elem,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull'),5:(2,'part_rudder'),100:(3,'fluid')})
if __name__=='__main__':refine(Path(sys.argv[1]),int(sys.argv[2]))
