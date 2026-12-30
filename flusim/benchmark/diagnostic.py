import run,sys,math,axis
from pathlib import Path
d=Path('wedge')
s=(d/'log.simpleFoam').read_text()
for l in s.splitlines():
 if 'patch hull y+' in l or 'FOAM Warning' in l:print(l)
p=d/'postProcessing'
f=run.monitor(p/'hullForces','force.dat')
u=run.monitor(p/'wake','U')
k=run.monitor(p/'wake','k')
def rows(file):return [list(map(float,l.replace('(',' ').replace(')',' ').split())) for l in file.read_text().splitlines() if l.strip() and not l.startswith('#')]
x,y,z=rows(f),rows(u),rows(k)
for i in [0,5,19,49,99,249,499,799,999,1199,1399,-30,-1]:
 if i>=len(x):continue
 print('HISTORY',x[i][0],*[round(-x[i][j]*2*math.pi/math.sin(axis.ANGLE),6) for j in (1,4,7)],'wake at L,main,port,fin',*[round(y[i][j],6) for j in (1,58,61,67)],'k',z[i][20],'max Uz',max(map(abs,y[i][3::3])))