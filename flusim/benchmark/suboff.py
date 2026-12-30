"""Public DTRC model 5470, AFF-1, 1:24. No measured force is used here.
Run with Python 3.9+ (no extra modules). Input for the released Flusim v1.0 runner.
The meridian follows Huang et al. 1989, DTRC/SHD-1298-01, Table 1.
Axial coordinate in ft measured aft, local vehicle coordinate +X forward.
"""
from math import pi,sqrt,sin,cos
import json,struct,hashlib,zipfile
from pathlib import Path
ft=.3048
L=14.291667
D=5/3*ft
SPEEDS=[5.92,10.,11.84,13.92,16.,17.99]
def radius(x):
    if x>=L or x<=0:return 0.
    if x<10/3:
        u=.3*x-1.
        return 5/6*(1.126395101*x*u**4+.442874707*x*x*u**3+1-u**4*(1.2*x+1))**(1/2.1)
    if x<10.645833:return 5/6
    h=.1175
    if x<13.979167:
        k=h*10
        b=1-h*h
        t=(13.979167-x)/(10/3)
        return 5/6*sqrt(h*h+k*t*t+(20*b-4*k-44.6244/3)*t**3+(-45*b+6*k+44.6244)*t**4+(36*b-4*k-44.6244)*t**5+(-10*b+k+44.6244/3)*t**6)
    return 5/6*h*sqrt(max(0.,1-((x-13.979167)/.3125)**2))
def build():
    stations=[10/3*(1-cos(pi*j/64)) for j in range(32)]+[10/3+(10.645833-10/3)*j/40 for j in range(40)]
    stations+=[10.645833+(13.979167-10.645833)*j/52 for j in range(52)]+[13.979167+.3125*sin(pi*j/20) for j in range(10)]+[L]
    def ring(x,offset=0):
        r=ft*radius(x)
        return [((L/2-x)*ft,r*cos((i+offset)*pi/32),r*sin((i+offset)*pi/32)) for i in range(64)]
    prev=ring(0)
    triangles=[]
    for k,x in enumerate(stations[1:]):
        cur=ring(x,.5 if k%2==0 else 0)
        if k%2==0:cur=cur[-1:]+cur[:-1]
        for i in range(64):
            if k>0:triangles.append((prev[i-1],prev[i],cur[i-1]))
            if x<L:triangles.append((prev[i],cur[i],cur[i-1]))
        prev=cur
    data=bytearray(struct.pack('<80sI',b'DTRC 5470 AFF-1 test model; FLU metres',len(triangles)))
    for a,c,b in triangles:
        p,q,r=(x-y for x,y in zip(b,a))
        u,v,w=(x-y for x,y in zip(c,a))
        n=(q*w-r*v,r*u-p*w,p*v-q*u)
        norm=sqrt(sum(x*x for x in n))
        data.extend(struct.pack('<12fH',*[x/norm for x in n],*a,*b,*c,0))
    return bytes(data)
def export(path):
    data=build()
    job={'schema':'flusim.foam.job.v1','jobId':'5470000000000100','stlSha256':hashlib.sha256(data).hexdigest(),'length':L*ft,'diameter':D,
         'area':pi*D*D/4,'rho':1000,'nu':1.e-6,'speeds':[x*1852/3600 for x in SPEEDS],'autoRefine':False}
    with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED) as z:
        for n,v in [('hull.stl',data),('job.json',json.dumps(job,indent=2).encode())]:
            z.writestr(zipfile.ZipInfo(n,(2026,12,30,0,0,0)),v,compress_type=zipfile.ZIP_DEFLATED)
    return job
if __name__=='__main__':print(export(Path('suboff-case.zip')))
