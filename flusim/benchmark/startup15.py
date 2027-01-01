"""Public fine-grid startup isolation. No load database produced."""
import os,sys,math,re,json,hashlib
from pathlib import Path
import study13
CASE=Path('sweepCase')
DURATION=.03
def check():
    m=json.loads((CASE/'condition.json').read_text())
    mesh=study13.mesh_read(CASE,m)
    if not mesh['layerPassed']:raise ValueError(mesh['layerFailure'])
    print('STARTUP_MESH',mesh['cells'],mesh['meshSha256'],mesh['lastLayerRows'])
def configure():
    m=json.loads((CASE/'condition.json').read_text())
    mesh=study13.mesh_read(CASE,m)
    if not mesh['layerPassed']:raise ValueError(mesh['layerFailure'])
    mode=os.environ['VARIANT']
    dt,co={'base':(1,1),'initial-half':(2,1),'courant-half':(1,2),'both-half':(2,2)}[mode]
    f=CASE/'system/controlDict'
    s=f.read_text()
    def value(key):
        return float(re.search(r'(?m)^'+key+r'\s+([^;]+);',s)[1])
    values=dict(deltaT=value('deltaT')/dt,maxCo=value('maxCo')/co,maxDeltaT=value('maxDeltaT'),
                endTime=DURATION,writeInterval=DURATION)
    for k,v in values.items():
        s,n=re.subn(r'(?m)^'+k+r'\s+[^;]+;',k+' '+format(v,'.15g')+';',s)
        if n!=1:raise ValueError('Missing '+k)
    f.write_text(s)
    (CASE/'startup15.json').write_text(json.dumps(dict(variant=mode,values=values,meshSha256=mesh['meshSha256'],
       cells=mesh['cells'],condition=m['condition'],eligibleForLoads=False),indent=2))
def report():
    q=json.loads((CASE/'startup15.json').read_text())
    log=(CASE/'log.pimpleFoam').read_text(errors='replace')
    times=[float(v) for v in re.findall(r'(?m)^Time = (\S+)',log)]
    dt=[float(v) for v in re.findall(r'(?m)^deltaT = (\S+)',log)]
    co=[float(v) for v in re.findall(r'Courant Number mean: .*?max: (\S+)',log)]
    peaks={}
    for f in (CASE/'postProcessing/wall').glob('*/yPlus.dat'):
        for line in f.read_text().splitlines():
            if not line.strip() or line.startswith('#'):continue
            t,p,lo,hi,mean=line.split()
            a=float(hi)
            if a>peaks.get(p,{}).get('max',-1):peaks[p]=dict(max=a,time=float(t))
    q.update(steps=len(times),lastTime=times[-1] if times else 0,minDt=min(dt,default=None),
             maxCo=max(co,default=None),wallPeaks=peaks,
             complete=bool(times and math.isclose(times[-1],DURATION,abs_tol=1e-9) and re.search(r'(?m)^End\s*$',log)))
    study13.save(CASE,q)
    print('STARTUP15',q)
if __name__=='__main__':
    {'check':check,'configure':configure,'report':report}[sys.argv[1]]()
