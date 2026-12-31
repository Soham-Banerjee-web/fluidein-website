"""Time-resolved diagnostics for the Flusim v1.3 powered-assembly study."""
import bisect
import math
import re
from pathlib import Path
import run
import sweep
import wall13
import rotor13
import grid_sweep as gs
from foamcase import require

def close(a,b):
    return math.isclose(a,b,abs_tol=1e-11,rel_tol=1e-8)

def solver_clock(log,clock):
    require(re.search(r'(?:OPENFOAM\s*=\s*|OpenFOAM-|Version\s*:\s*)v?2606\b',log,re.I)
            and 'pimpleFoam' in log, 'Expected OpenCFD v2606 pimpleFoam')
    require(re.search(r'(?m)^\s*End\s*$',log) and not re.search(
            r'FOAM FATAL|floating point exception(?! trapping enabled \(FOAM_SIGFPE\)\.)|\b(?:nan|inf)\b',log,re.I),
            'Incomplete or nonfinite transient solve')
    dt=clock['maxDeltaT']
    times=[]; peak=0; continuity=0; worst={}
    starts=list(re.finditer(r'(?m)^Time\s*=\s*('+run.NUM+r')\s*$',log))
    for j,m in enumerate(starts):
        end=starts[j+1].start() if j+1<len(starts) else len(log)
        chunk=log[m.end():end]
        t=float(m[1])
        require(0<t-(times[-1] if times else 0)<=dt*(1+1e-6),'Time missing, duplicated or above rotor limit')
        times.append(t)
        if t<clock['start']:continue
        require(not re.search(r'bounding (?:k|omega),',chunk),'Turbulence clipping in the analysis window')
        vals=re.findall(r'continuity errors\s*:\s*sum local\s*=\s*('+run.NUM+')',chunk)
        require(vals and 0<=float(vals[-1])<=1.e-4,'Missing or excessive local continuity error')
        continuity=max(continuity,float(vals[-1]))
        for field in ('Ux','Uy','Uz','p','k','omega'):
            final=re.findall(r'Solving for '+field+r',\s*Initial residual\s*=\s*'+run.NUM+
                             r',\s*Final residual\s*=\s*('+run.NUM+')',chunk)
            require(final and 0<=float(final[-1])<=1.e-5,'Missing or excessive final residual for '+field)
            worst[field]=max(worst.get(field,0),float(final[-1]))
    require(times and close(times[-1],clock['end']) and worst,'Incomplete time interval')
    co=[float(x) for x in re.findall(r'Courant Number mean:\s*'+run.NUM+r'\s+max:\s*('+run.NUM+')',log)]
    require(len(co)>=len(times) and all(0<=v<=1 for v in co),'Missing or excessive Courant number')
    return times,dict(maxCo=max(co),maxLocalContinuity=continuity,finalResidualMax=worst)

def records(path,n,times,first):
    rows=[]
    i=0
    with Path(path).open() as source:
        for line in source:
            text=line.split('#',1)[0].strip()
            if not text:continue
            data=list(map(float,text.replace('(',' ').replace(')',' ').split()))
            require(len(data)==n+1 and all(math.isfinite(x) and abs(x)<1e20 for x in data),
                    'Bad record or probe outside mesh in '+str(path))
            require(i<len(times) and close(data[0],times[i]),'Missing or misaligned samples in '+str(path))
            if i>=first:rows.append(data[1:])
            i+=1
    require(i==len(times),'Short monitor file '+str(path))
    return rows

class Window:
    """Trapezoid weights on the actual CFD clock, clipped at both boundaries."""
    def __init__(self,times,clock):
        start,end=clock['start'],clock['end']
        require(len(times)>=3 and times[0]<=start<end and close(times[-1],end)
                and all(0<b-a<=clock['maxDeltaT']*1.00001 for a,b in zip(times,times[1:])),
                'Missing time points in measurement window')
        self.first=bisect.bisect_right(times,start)-1
        self.t=times[self.first:-1]+[end]
        t=self.t
        def weights(lo,hi):
            w=[0.]*len(t)
            for i,(a,b) in enumerate(zip(t,t[1:])):
                left,right=max(lo,a),min(hi,b)
                if right<=left:continue
                h=(right-left)/(hi-lo)
                beta=((right+left)*.5-a)/(b-a)
                w[i]+=h*(1-beta);w[i+1]+=h*beta
            require(close(sum(w),1.),'Incomplete phase coverage')
            return w
        self.w=weights(start,end)
        self.early=weights(start,(start+end)/2)
        self.late=weights((start+end)/2,end)
        angles=[math.tau*clock['bladePassHz']*v for v in t]
        self.cos=[w*math.cos(a) for w,a in zip(self.w,angles)]
        self.sin=[w*math.sin(a) for w,a in zip(self.w,angles)]

    def mean(self,x):
        require(len(x)==len(self.t),'Window length mismatch')
        return math.fsum(map(float.__mul__,self.w,x))

    def stats(self,x):
        mean=self.mean(x)
        dev=[v-mean for v in x]
        def dot(y,w):return math.fsum(a*b for a,b in zip(y,w))
        return dict(mean=mean,rms=math.sqrt(max(0,self.mean([v*v for v in dev]))),
                    bpfAmplitude=2*math.hypot(dot(dev,self.cos),dot(dev,self.sin)),
                    halfChange=dot(x,self.late)-dot(x,self.early))

def loads(folder,times,win,back,hinge=None):
    out={}; trace={}
    for file,suffix in [('force.dat','ForceN'),('moment.dat','MomentNm')]:
        raw=records(run.monitor(folder,file),9,times,win.first)
        for r in raw:
            require(all(abs(r[i]-r[i+3]-r[i+6])<1e-6*max(1,*map(abs,r)) for i in range(3)),
                    'Pressure and viscous components disagree with total loads')
        key=suffix[0].lower()+suffix[1:]
        for j,name in enumerate((key,'pressure'+suffix,'viscous'+suffix)):
            data=[sweep.transform(back,r[3*j:3*j+3]) for r in raw]
            if j:
                out[name]=[win.mean(a) for a in zip(*data)]
            else:
                trace[name]=data
                stats=[win.stats(a) for a in zip(*data)]
                out[name]=[v['mean'] for v in stats]
                out[name+'Stats']=stats
    if hinge:
        out.update(sweep.hinge_loads(out,**hinge))
        arm=hinge['pivot'];axis=hinge['axis']
        def project(f,m):
            offset=sweep.cross(arm,f)
            return math.fsum(q*(u-v) for q,u,v in zip(axis,m,offset))/math.hypot(*axis)
        out['hingeStats']=win.stats([project(f,m) for f,m in zip(trace['forceN'],trace['momentNm'])])
    return out,trace

def reduce_case(case,meta,mesh,log):
    cfg=meta['timing'];row=meta['condition']
    speed=row['speed']
    times,quality=solver_clock(log,cfg)
    win=Window(times,cfg)
    rotor=meta['rotor13']
    check=rotor13.audit(log,rotor)
    require(check['steps']==len(times) and check['rampComplete'] and close(check['endTime'],times[-1]),
            'Rotor coverage disagrees with PIMPLE')
    tlog=[float(line.split()[2]) for line in log.splitlines() if line.strip().startswith('FLUSIM_ROTOR ')]
    unique=list(dict.fromkeys(tlog))
    require(len(unique)==len(times) and all(close(a,b) for a,b in zip(unique,times)),
            'Rotor times disagree with PIMPLE')
    post=case/'postProcessing'
    wall=wall13.audit_history(mesh,run.monitor(post/'wall','yPlus.dat'),start=cfg['start'],end=times[-1],
                              times=times,strict=False)
    issues=list(wall['issues'])
    if cfg['warmupTurns']<cfg['recommendedWarmupTurns']:issues.append('Short warm-up. Exploratory run only.')
    back=sweep.transpose(meta['bodyToWind'])
    results={};total=None
    for name,folder in [('total','hullForces'),*meta['loadMonitors'].items()]:
        entry,series=loads(post/folder,times,win,back,meta['hinges'].get(name))
        results[name]=entry
        if name=='total':
            total={k:[list(v) for v in data] for k,data in series.items()}
        else:
            for k,history in series.items():
                for v,patch in zip(total[k],history):
                    for i in range(3):v[i]-=patch[i]
        for k,tol in gs.ABS_LIMIT.items():
            for i,q in enumerate(entry[k+'Stats']):
                if abs(q['halfChange'])>tol+.02*abs(q['mean']):issues.append(f'{name} {k} {"xyz"[i]} drift')
        if 'hingeStats' in entry:
            q=entry['hingeStats']
            if abs(q['halfChange'])>.002+.02*abs(q['mean']):issues.append(name+' hinge drift')
    for k,data in total.items():
        limit=1.e-5*max(1,sum(math.hypot(*results[p][k]) for p in meta['patches']))
        require(all(math.hypot(*v)<limit for v in data),'Wetted loads do not sum across patches')
    n=len(meta['wakePositions'])
    def wake_data(name,width):
        return records(run.monitor(post/'wake',name),width*n,times,win.first)
    u,k,w=wake_data('U',3),wake_data('k',1),wake_data('omega',1)
    scale=speed+math.sqrt(2*rotor['thrustN']/(rotor['rho']*math.pi*rotor['radiusM']**2))
    require(all(abs(x)<10*scale for row_ in u for x in row_) and
            all(0<=x<100*scale**2 for row_ in k for x in row_) and
            all(0<x<1e12 for row_ in w for x in row_), 'Nonphysical velocity or turbulence at a wake station')
    wake=[]
    for i,point in enumerate(meta['wakePositions']):
        body=[sweep.transform(back,r[3*i:3*i+3]) for r in u]
        components=[win.stats(x) for x in zip(*body)]
        axial=win.stats([-v[0] for v in body])
        ti=win.stats([math.sqrt(2*r[i]/3)/speed for r in k])
        if math.hypot(*(q['halfChange'] for q in components))>.02*speed or abs(ti['halfChange'])>.01:
            issues.append('Wake station '+str(i+1)+' drift')
        wake.append(dict(positionSolverM=point,meanU=[q['mean'] for q in components],axial=axial,
                         turbulenceIntensity=ti['mean'],tiHalfChange=ti['halfChange'],
                         meanOmega=win.mean([r[i] for r in w])))
    return dict(schema='flusim.transient.point.v1',archiveSha256=meta['archiveSha256'],
                jobId=meta['jobId'],condition=row,grid=meta['grid'],cells=mesh['cells'],
                timing=cfg,rotor=rotor,quality=quality,sourceAudit=check,wall=wall,loads=results,
                wake=wake,screenPassed=not issues,issues=issues,databaseReleased=False)
