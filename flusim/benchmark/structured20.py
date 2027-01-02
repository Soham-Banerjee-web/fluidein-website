"""Independent structured four-sector O-grid topology experiment."""
import math,json,sys
from pathlib import Path
from conforming20 import msh
def generate(case,n=32,nr=12,nz=8):
    if n%4:raise ValueError('Four equal conforming sectors required')
    pts={};elem=[]
    def i(r,a,z):return 1+(z*(nr+1)+r)*n+(a%n)
    for z in range(nz+1):
        for r in range(nr+1):
            radius=.5+2.5*(r/nr)**1.4
            for a in range(n):
                t=2*math.pi*a/n
                pts[i(r,a,z)]=(radius*math.cos(t),radius*math.sin(t),z/nz)
    for z in range(nz):
        for r in range(nr):
            for a in range(n):
                q=(i(r,a,z),i(r+1,a,z),i(r+1,a+1,z),i(r,a+1,z),
                   i(r,a,z+1),i(r+1,a,z+1),i(r+1,a+1,z+1),i(r,a+1,z+1))
                elem.append((5,100,q))
                if r==0:elem.append((3,4,(q[0],q[4],q[7],q[3])))
                if r==nr-1:elem.append((3,3,(q[1],q[2],q[6],q[5])))
                if z==0:elem.append((3,2,(q[0],q[3],q[2],q[1])))
                if z==nz-1:elem.append((3,1,(q[4],q[5],q[6],q[7])))
    msh(case/'alternative.msh',pts,elem,{1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,'hull'),100:(3,'fluid')})
    (case/'structured20.json').write_text(json.dumps(dict(cells=n*nr*nz,sectors=4,scope='annular cylinder topology only'),indent=2))
    m=json.loads((case/'condition.json').read_text());m['patches']=['hull']
    (case/'condition.json').write_text(json.dumps(m))
if __name__=='__main__':generate(Path(sys.argv[1]))
