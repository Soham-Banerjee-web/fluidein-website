"""Synthetic closed NACA and axisymmetric topology fixtures; no experimental claims."""
import math,json,sys
from pathlib import Path
import surface20 as s
def foil():
    m=40
    x=[(1-math.cos(math.pi*i/m))/2 for i in range(m+1)]
    def yt(t):return .6*(.2969*math.sqrt(t)-.126*t-.3516*t*t+.2843*t**3-.1036*t**4)
    ring=[(t,yt(t)) for t in x]+[(t,-yt(t)) for t in reversed(x[1:-1])]
    n=len(ring);p=[(a,b,z) for z in (-.25,.25) for a,b in ring]
    f=[]
    for i in range(n):
        j=(i+1)%n;f.extend([(i,j,n+j),(i,n+j,n+i)])
    for k in (0,1):
        c=len(p);p.append((.4,0.,(-.25,.25)[k]))
        for i in range(n):f.append((c,k*n+i,k*n+(i+1)%n))
    return p,s.orient(p,f)[0]
def hull():
    n=32;nr=24;p=[(-1.,0.,0.)]
    for k in range(1,nr):
        t=math.pi*k/nr
        for j in range(n):
            u=2*math.pi*j/n;p.append((-math.cos(t),.17*math.sin(t)*math.cos(u),.17*math.sin(t)*math.sin(u)))
    end=len(p);p.append((1.,0.,0.));f=[]
    for j in range(n):
        f.append((0,1+j,1+(j+1)%n));a=1+(nr-2)*n
        f.append((end,a+j,a+(j+1)%n))
    for k in range(nr-2):
        a=1+k*n;b=a+n
        for j in range(n):
            l=(j+1)%n;f.extend([(a+j,a+l,b+l),(a+j,b+l,b+j)])
    return p,s.orient(p,f)[0]
def apply(case,name):
    p,f=(foil() if name=='foil' else hull())
    tri=case/'constant/triSurface'
    s.write(tri/'hull.stl',p,f);s.write(tri/'assembly.stl',p,f)
    m=json.loads((case/'condition.json').read_text());m['patches']=['hull']
    m['mesh']['patchTargets']={'hull':m['mesh']['patchTargets']['hull']}
    m['mesh']['wallPlan13']['patches']={'hull':m['mesh']['wallPlan13']['patches']['hull']}
    m['mesh'].pop('diskTarget',None);m['fixtureOnly']=name
    (case/'condition.json').write_text(json.dumps(m,indent=2))
if __name__=='__main__':apply(Path(sys.argv[1]),sys.argv[2])
