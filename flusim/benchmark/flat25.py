"""Adaptive25: budgeted metric conditioning, conforming open perimeter and curved coupons."""
import json,math,sys
from pathlib import Path
from conforming20 import msh

def policy(kind,requested,periodic):
    if kind not in ('hex','prism') or requested<=0:raise ValueError('invalid ratio')
    # Conservative starting target, not a universal mesh-quality criterion.
    return min(requested,16 if periodic else 8)

def generate(case,kind,requested,periodic,bend=0.,n=20,layers=18,first=1.60900435e-5,growth=1.18,fixed_span=None,saddle=False):
    if periodic and bend:raise ValueError('Curved coupon uses open boundary faces')
    ratio=policy(kind,requested,periodic);edge=ratio*first
    if fixed_span is not None:
        edge=fixed_span/n;ratio=edge/first
        if ratio>policy(kind,requested,periodic)*(1+1e-10):raise ValueError("Fixed-domain ratio exceeds design limit")
    # Fixed panel count for local manufactured experiment; changed span is explicit.
    h=[0.]
    for k in range(layers):h.append(h[-1]+first*growth**k)
    span=n*edge;R=span/bend if bend else None
    if R is not None and h[-1]>.45*R:raise ValueError('Curvature clearance exceeded')
    pts={};elem=[];np=nh=0
    def node(i,j,k):return 1+(k*(n+1)+j)*(n+1)+i
    for k,z in enumerate(h):
        for j in range(n+1):
            for i in range(n+1):
                x=i*edge
                if R:
                    theta=x/R
                    loc=((R-z)*math.sin(theta),j*edge,R-(R-z)*math.cos(theta))
                else:loc=(x,j*edge,z)
                if saddle:
                    # Small second-axis curvature, keeping the same parametric physical geometry across grids.
                    yy=j*edge;amplitude=.04*span
                    loc=(loc[0],loc[1],loc[2]+amplitude*math.sin(math.pi*x/span)*math.sin(math.pi*yy/span))
                pts[node(i,j,k)]=loc
    for j in range(n):
        for i in range(n):
            q=((i,j),(i+1,j),(i+1,j+1),(i,j+1))
            # The open perimeter is a conforming single hex ring, not a
            # hanging-node transition. Interior prism side faces are quads.
            guard=not periodic and (i in (0,n-1) or j in (0,n-1))
            panels=[q] if kind=='hex' or guard else [(q[0],q[1],q[2]),(q[0],q[2],q[3])]
            for panel in panels:
                ishex=len(panel)==4
                if ishex:nh+=layers
                else:np+=layers
                for k in range(layers):
                    a=tuple(node(x,y,k) for x,y in panel);b=tuple(node(x,y,k+1) for x,y in panel)
                    elem.append((5 if ishex else 6,100,a+b))
                    if k==0:elem.append((3 if ishex else 2,5,a[::-1]))
                    if k==layers-1:elem.append((3 if ishex else 2,6,b))
                    for m,(x,y) in enumerate(panel):
                        z=(m+1)%len(panel);X,Y=panel[z]
                        tag=1 if x==X==0 else 2 if x==X==n else 3 if y==Y==0 else 4 if y==Y==n else 0
                        if tag:elem.append((3,tag,(a[m],a[z],b[z],b[m])))
    msh(case/'alternative.msh',pts,elem,{1:(2,'xmin'),2:(2,'xmax'),3:(2,'ymin'),4:(2,'ymax'),5:(2,'hull'),6:(2,'top'),100:(3,'fluid')})
    m=json.loads((case/'condition.json').read_text());m['patches']=['hull'];(case/'condition.json').write_text(json.dumps(m))
    if periodic:
        patches=[]
        for a,b,v in [('xmin','xmax',(span,0,0)),('xmax','xmin',(-span,0,0)),('ymin','ymax',(0,span,0)),('ymax','ymin',(0,-span,0))]:
            v=' '.join(map(str,v));patches.append(f'{{ name cyclic_{a}; patchInfo {{ type cyclic; neighbourPatch cyclic_{b}; transform translational; separationVector ({v}); }} constructFrom patches; patches ({a}); }}')
        (case/'system/createPatchDict').write_text('FoamFile { version 2.0; format ascii; class dictionary; object createPatchDict; }\npointSync false;\npatches (\n'+'\n'.join(patches)+'\n);\n')
    return dict(kind=kind,requestedRatio=requested,ratio=ratio,periodic=periodic,bendRadians=bend,cells=np+nh,prisms=np,hexes=nh,n=n,layers=layers,firstLayerM=first,panelEdgeM=edge,growth=growth,requestedSpanM=n*requested*first,actualSpanM=span,guardRing=not periodic,scope='fixed physical parametric coupon; geometry sampled at different panel counts, no flow convergence' if fixed_span else 'local conditioning experiment; resized coupon, not equal-domain mesh convergence',saddle=saddle)

if __name__=='__main__':
    p=Path(sys.argv[1]);q=generate(p,sys.argv[2],float(sys.argv[3]),sys.argv[4]=='periodic',float(sys.argv[5]));(p/'flat24.json').write_text(json.dumps(q,indent=2))
