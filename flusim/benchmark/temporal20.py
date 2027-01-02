"""Fixed-mesh physical startup time-step study; no full-mission claims."""
import json,math,re,sys,shutil,tempfile
from pathlib import Path
import sweep,flow15,transient13 as tr,conforming20,run
from uncertainty20 import gci
END=.016
def need(ok,msg):
    if not ok:raise ValueError(msg)
def prepare(case,div):
    need(div in (1,2,4,8),'Invalid step divisor')
    m=json.loads((case/'condition.json').read_text());q=json.loads((case/'hybrid20.json').read_text())
    need(q.get('strictTopologyPassed') is True and q['meshSha256']==conforming20.mesh_digest(case),'Missing qualified mesh')
    need(m['pose']=='tow-15' and m['grid']=='standard','Wrong matched startup case')
    dt=.0001/div
    # Generate independent clean transient dictionaries from the identical row.
    job,study,blobs,geom=sweep.read_sweep(Path('multipart.zip'))
    with tempfile.TemporaryDirectory() as temp:
        p=Path(temp)/'fresh';p.mkdir()
        sweep.prepare(p,job,study,blobs,geom,flow15.FLOWS['tow-15'],'standard',1600)
        tr.pimple(p,dict(end=END,maxDeltaT=dt,maxCo=.55))
        ctrl=p/'system/controlDict';s=ctrl.read_text()
        s=re.sub(r'(?m)^deltaT\s+[^;]+;',f'deltaT {dt:.12g};',s)
        s=s.replace('adjustTimeStep yes;','adjustTimeStep no;')
        ctrl.write_text(s)
        for name in ('controlDict','fvSchemes','fvSolution'):shutil.copyfile(p/'system'/name,case/'system'/name)
    (case/'temporal20-plan.json').write_text(json.dumps(dict(divisor=div,dt=dt,end=END,meshSha256=q['meshSha256'],scope='unpowered short startup'),indent=2))
def samples(path,dt,columns):
    out=[]
    for l in path.read_text().splitlines():
        a=l.split('#',1)[0].replace('(',' ').replace(')',' ').split()
        if not a:continue
        ts,*vals=map(float,a)
        need(len(vals)==columns and all(math.isfinite(v) and abs(v)<1e20 for v in vals),'Invalid transient sample')
        if abs(ts)<1e-12:continue
        need(abs(ts-dt*(len(out)+1))<1e-9,'Missing/duplicate time sample')
        out.append(vals)
    need(len(out)==round(END/dt),'Incomplete trace')
    return out
def report(case):
    q=json.loads((case/'temporal20-plan.json').read_text());dt=q['dt']
    log=(case/'log.pimple20').read_text()
    times=[float(v) for v in re.findall(r'(?m)^Time = ([\d.eE+-]+)\s*$',log)]
    need(len(times)==round(END/dt) and abs(times[-1]-END)<1e-9 and re.search(r'(?m)^\s*End\s*$',log),'Incomplete transient solver')
    need(not re.search(r'FOAM FATAL|\bnan\b|\binf\b',log,re.I),'Solver nonfinite or fatal')
    co=[float(v) for v in re.findall(r'Courant Number mean:\s*[\d.eE+-]+\s*max:\s*([\d.eE+-]+)',log)]
    need(co and max(co)<=.55,'Courant limit exceeded')
    post=case/'postProcessing';vals={}
    for key in ('force','moment'):
        d=samples(run.monitor(post/'hullForces',key+'.dat'),dt,9)
        for v in d:need(all(abs(v[i]-v[i+3]-v[i+6])<=1e-5*max(1.,abs(v[i])) for i in range(3)),'Load components inconsistent')
        d=d[len(d)//2:];vals[key]=[sum(v[i] for v in d)/len(d) for i in range(3)]
    # Probe traces must be complete; no extrapolation or missing-value substitution.
    n=len(json.loads((case/'condition.json').read_text())['wakePositions'])
    for field,cols in [('U',3*n),('k',n),('omega',n)]:samples(run.monitor(post/'wake',field),dt,cols)
    q.update(passed=True,maxCo=max(co),steps=len(times),loads=vals)
    (case/'temporal20.json').write_text(json.dumps(q,indent=2))
def compare(root,out):
    rows={}
    for p in root.rglob('temporal20.json'):
        q=json.loads(p.read_text());need(q.get('passed') is True,'Unqualified temporal trace')
        need(q['divisor'] not in rows,'Duplicate time point');rows[q['divisor']]=q
    result=dict(passed=False,scope='0.016 s startup only',missing=[d for d in (1,2,4,8) if d not in rows])
    if not result['missing']:
        q=[rows[d] for d in (1,2,4,8)]
        need(len({x['meshSha256'] for x in q})==1,'Different mesh')
        changes={}
        for key in ('force','moment'):
            x=[v['loads'][key] for v in q]
            changes[key]=[math.dist(a,b)/max(math.hypot(*b),1e-9) for a,b in zip(x,x[1:])]
        result.update(relativeChanges=changes,passed=all(max(v[-2:])<=.02 for v in changes.values()))
        result['dragGCI']=gci([x['dt'] for x in q[-3:]],[-x['loads']['force'][0] for x in q[-3:]])
    out.write_text(json.dumps(result,indent=2));print(result)
    if not result['passed']:raise SystemExit(2)
if __name__=='__main__':
    a=sys.argv[1];p=Path(sys.argv[2])
    if a=='prepare':prepare(p,int(sys.argv[3]))
    elif a=='report':report(p)
    elif a=='compare':compare(p,Path(sys.argv[3]))
