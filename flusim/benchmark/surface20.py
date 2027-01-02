"""Exact-coordinate STL topology repair; no geometric smoothing or displacement."""
import math,struct
from collections import defaultdict,deque
from pathlib import Path

def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def mul(a,k):return tuple(x*k for x in a)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def norm(a):return math.sqrt(dot(a,a))
def unit(a):
    n=norm(a)
    if n<=1e-20:raise ValueError('Degenerate normal')
    return mul(a,1/n)
def volume(a,b,c,d):return dot(cross(sub(b,a),sub(c,a)),sub(d,a))/6

def read(path):
    raw=path.read_bytes()
    if len(raw)<84 or len(raw)!=84+50*struct.unpack_from('<I',raw,80)[0]:raise ValueError('Expected binary static STL')
    pts=[];ids={};faces=[];seen=set();dupes=0
    for row in struct.iter_unpack('<12fH',raw[84:]):
        p=[tuple(float(x) for x in row[3+3*i:6+3*i]) for i in range(3)]
        if not all(math.isfinite(x) for a in p for x in a):raise ValueError('Nonfinite STL')
        face=[]
        for a in p:
            if a not in ids:ids[a]=len(pts);pts.append(a)
            face.append(ids[a])
        k=tuple(sorted(face))
        if len(set(face))!=3 or norm(cross(sub(p[1],p[0]),sub(p[2],p[0])))<1e-14:raise ValueError('Degenerate triangle; repair approval required')
        if k in seen:dupes+=1;continue
        seen.add(k);faces.append(tuple(face))
    faces,flips=orient(pts,faces)
    return pts,faces,dict(vertices=len(pts),triangles=len(faces),duplicateTrianglesRemoved=dupes,windingCorrections=flips,geometryMoved=False)

def orient(pts,faces):
    edges=defaultdict(list)
    for i,f in enumerate(faces):
        for a,b in zip(f,f[1:]+f[:1]):edges[tuple(sorted((a,b)))].append((i,a<b))
    if not edges or any(len(v)!=2 for v in edges.values()):raise ValueError('Open or nonmanifold edge; repair approval required')
    graph=defaultdict(list)
    for (i,a),(j,b) in edges.values():
        graph[i].append((j,a==b));graph[j].append((i,a==b))
    sign={0:False};todo=deque([0])
    while todo:
        i=todo.popleft()
        for j,t in graph[i]:
            w=sign[i]^t
            if j in sign and sign[j]!=w:raise ValueError('Nonorientable surface')
            if j not in sign:sign[j]=w;todo.append(j)
    if len(sign)!=len(faces):raise ValueError('Disconnected solid')
    out=[(a,c,b) if sign[i] else (a,b,c) for i,(a,b,c) in enumerate(faces)]
    v=sum(dot(pts[a],cross(pts[b],pts[c]))/6 for a,b,c in out)
    if abs(v)<1e-12:raise ValueError('Zero enclosed volume')
    if v<0:out=[(a,c,b) for a,b,c in out]
    return out,sum(a!=b for a,b in zip(faces,out))

def write(path,p,f):
    with path.open('wb') as out:
        out.write(b'Flusim exact topology repair'.ljust(80,b' '));out.write(struct.pack('<I',len(f)))
        for a,b,c in f:
            n=unit(cross(sub(p[b],p[a]),sub(p[c],p[a])))
            out.write(struct.pack('<12fH',*n,*p[a],*p[b],*p[c],0))
def subdivide(p,f,levels):
    p=list(p)
    for _ in range(levels):
        m={};out=[]
        def mid(a,b):
            k=tuple(sorted((a,b)))
            if k not in m:m[k]=len(p);p.append(mul(add(p[a],p[b]),.5))
            return m[k]
        for a,b,c in f:
            ab,bc,ca=mid(a,b),mid(b,c),mid(c,a)
            out.extend([(a,ab,ca),(ab,b,bc),(ca,bc,c),(ab,bc,ca)])
        f=out
    return p,f
def inside(x,p,f):
    total=0.
    for a,b,c in f:
        a,b,c=(sub(p[i],x) for i in (a,b,c))
        na,nb,nc=map(norm,(a,b,c))
        total+=2*math.atan2(dot(a,cross(b,c)),na*nb*nc+dot(a,b)*nc+dot(b,c)*na+dot(c,a)*nb)
    return abs(total)>2*math.pi
def seed(p,f):
    m=tuple(sum(x[k] for x in p)/len(p) for k in range(3))
    if inside(m,p,f):return m
    for a,b,c in f[:50]:
        n=unit(cross(sub(p[b],p[a]),sub(p[c],p[a])))
        q=sub(mul(add(add(p[a],p[b]),p[c]),1/3),mul(n,1e-6))
        if inside(q,p,f):return q
    raise ValueError('No verified cavity seed')
def normals(p,f):
    incident=[[] for _ in p]
    for a,b,c in f:
        n=unit(cross(sub(p[b],p[a]),sub(p[c],p[a])))
        for i in (a,b,c):incident[i].append(n)
    out=[]
    # Solve small half-space feasibility problem for extrusion directions.
    # A direction needs positive projection onto each adjacent face normal.
    # No vertex may be moved on the physical STL wall.
    for ns in incident:
        v=unit(tuple(sum(n[k] for n in ns) for k in range(3)))
        for _ in range(200):
            worst=min(ns,key=lambda n:dot(v,n));d=dot(v,worst)
            if d>=.02:break
            v=unit(add(v,mul(worst,.08-d)))
        if min(dot(v,n) for n in ns)<.01:raise ValueError('No consistent outward layer direction at sharp/nonconvex vertex')
        out.append(v)
    return out
def repair(case):
    import json
    meta=json.loads((case/'condition.json').read_text())
    tri=case/'constant/triSurface';d=case/'repaired';d.mkdir(exist_ok=True)
    rows={}
    for name in meta['patches']:
        p,f,q=read(tri/(name+'.stl'));write(d/(name+'.stl'),p,f);rows[name]=q
    (case/'geometry20.json').write_text(json.dumps(rows,indent=2))
    candidate='hybrid' if len(rows)>1 else 'conforming-tetra'
    # Structured selection is only permitted by an explicit analytic fixture,
    # not guessed from an arbitrary uploaded triangulated hull.
    dump=dict(candidate=candidate,patches=list(rows),geometryMoved=False,
              structuredRequiresVerifiedTopology=True,
              scope='benchmark geometry recommendation; not a qualified mesh')
    (case/'selection20.json').write_text(json.dumps(dump,indent=2))
    return rows
