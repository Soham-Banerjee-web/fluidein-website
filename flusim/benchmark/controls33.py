"""Isolated, articulated overset components. Never calls a full AUV solver."""
from pathlib import Path
import sys,json,re,math
import numpy as np
import surface20,frame32,gate32,mask32
from gate32 import require
TIME=.0032
CO=.65
TARGET=.54
DT=4e-5
CEILING=.0001
PARTS=('part_elevator','part_aileron_port','part_aileron_starboard')

def reference(case,part):
    m=json.loads((case/'condition.json').read_text())
    fluid=json.loads((case/'job.json').read_text())
    h=m['hinges'][part]
    require(part in PARTS and np.allclose(m['bodyToWind'],np.eye(3)),'Unsupported control frame')
    surf=np.asarray(surface20.read(case/'constant/triSurface'/(part+'.stl'))[0])
    centre=(surf.min(0)+surf.max(0))*.5
    # Right handed change of basis from the body to local (x, -z, y).
    R=np.array([[1.,0,0],[0,0,-1],[0,1,0]])
    axis=R@np.asarray(h['axis'])
    require(np.allclose(abs(axis),[0,0,1]),'Expected a spanwise hinge')
    local=R@(np.array(h['pivot'])-centre)
    require(np.isfinite(local).all() and all(np.isfinite(k) and k>0 for k in (m['condition']['speed'],fluid['nu'],fluid['rho'])),'Invalid model')
    return dict(hingeBodyM=h['pivot'],axis=h['axis'],axisLocal=axis.tolist(),hingeLocalM=local.tolist(),
                inflow=[-m['condition']['speed'],0,0],nu=fluid['nu'],rho=fluid['rho'],
                meshOriginBodyM=centre.tolist(),bodyToLocal=R.tolist(),archiveSha256=m['archiveSha256'])

def prepare(root,step,angle):
    import overset31 as pilot
    case=Path('sweepCase')
    frame=reference(case,pilot.part)
    pilot.prepare()
    pilot.setup(root,angle,step,True,control=frame)
    path=root/'constant/dynamicMeshDict'
    path.write_text(path.read_text().replace('axis (0 0 1);','axis '+frame32.vector(frame['axisLocal'])+';'))
    path=root/'system/controlDict'
    content=path.read_text()
    content=re.sub('endTime [0-9.]+; deltaT [0-9.]+;',f'endTime {TIME}; deltaT {DT}; adjustTimeStep yes; maxCo {TARGET}; maxDeltaT {CEILING}; timePrecision 12;',content)
    content=re.sub('writeControl timeStep; writeInterval [0-9]+;',f'writeControl adjustableRunTime; writeInterval {TIME};',content,count=1)
    require('adjustTimeStep yes;' in content and 'adjustableRunTime' in content,'Missing adaptive controls')
    path.write_text(content)
    p=root/'pilot.json';data=json.loads(p.read_text())
    data.update(adaptive=True,steps=None,minimumSteps=32,stopTime=TIME,maxCo=CO,controllerTarget=TARGET,initialDt=DT,maxDt=CEILING,scope='Isolated moving control, laminar startup. No assembled or hydrodynamic qualification.')
    p.write_text(json.dumps(data,indent=2,allow_nan=False))

def clock(log,target):
    times=np.array([float(t) for t in re.findall(r'(?m)^Time = (\S+)',log)])
    dt=np.diff(np.r_[0.,times])
    require(len(dt)>=32 and np.isfinite(dt).all() and dt.min()>0 and dt.max()<=CEILING+1e-11 and
            abs(times[-1]-target)<1e-10,'Incomplete physical interval')
    co=np.array([float(x) for x in re.findall(r'Courant Number mean: .*?max:\s+(\S+)',log)])
    require(len(co)>=len(dt) and np.isfinite(co).all() and (co>=0).all(),'Bad Courant trace')
    # OpenFOAM reports Co for the previous dt before selecting each new dt.
    # Use the known previous interval after startup.
    est=co[-len(dt)+1:]*dt[1:]/dt[:-1]
    require(co.max()<=CO and est.max()<=CO,'Courant control ineffective')
    return times,dict(minDt=float(dt.min()),maxDt=float(dt.max()),reportedPeakCo=float(co.max()),predictedPeakCoAfterStartup=float(est.max()),steps=len(dt))

def audit(root):
    p=json.loads((root/'pilot.json').read_text())
    log=(root/'log.solve').read_text()
    require('Mesh OK.' in (root/'log.mesh').read_text() and re.search(r'(?m)^End\s*$',log) and not re.search(r'FOAM FATAL|\b(nan|inf)\b|orphan(s| cells)?\s*:\s*[1-9]',log,re.I),'Incomplete solver')
    times,stats=clock(log,TIME)
    n=len(times)
    require(n==len(np.unique(times)) and p['adaptive'] is True and p['stopTime']==TIME and p['controllerTarget']==TARGET and p['maxCo']==CO,'Clock metadata mismatch')
    linear=gate32.numerical(log,n)
    flux=np.array([float(v) for v in re.findall(r'global = ([^,]+), cumulative',log)])
    require(len(flux)==2*n and np.isfinite(flux).all() and abs(flux).max()<1e-5,'Continuity failed')
    series=[list(map(int,re.findall(r'(?m)^\s*'+k+r'\s*:\s*(\d+)',log))) for k in ('calculated','interpolated','hole')]
    require(all(len(v)==n for v in series),'Incomplete coverage')
    dims=p['frame']['shape'];bg=p['backgroundCells']
    require(np.prod(dims)==bg and p['cells']-bg==11664,'Grid ordering changed')
    rows=[]
    folders={float(q.name):q for q in root.iterdir() if q.is_dir() and re.fullmatch(r'[0-9.eE+-]+',q.name)}
    for (c,i,h),t in zip(zip(*series),times):
        folder=folders[t]
        mask,flags=[mask32.field(folder/k,p['cells']) for k in ['cellMask','interpolatedCells']]
        r=mask32.compare(mask,flags,dims,[c,i,h])
        r.update(time=float(t),countsOK=bool(c+i+h==p['cells'] and c>.6*bg and i>0 and 0<h<.3*bg))
        rows.append(r)
    loads={}
    for term in ['force','moment']:
        path=root/'postProcessing/loads/0'/(term+'.dat')
        a=np.array([[float(x) for x in line.replace('(',' ').replace(')',' ').split()] for line in path.read_text().splitlines() if line.strip() and not line.startswith('#')])
        require(len(a)==n and np.isfinite(a).all() and np.allclose(a[:,0],times,atol=1e-10,rtol=0) and np.allclose(a[:,1:4],a[:,4:7]+a[:,7:10],atol=1e-7,rtol=1e-5),'Load history mismatch')
        b=a[times>=TIME/2,1:4]
        loads[term]=dict(relativePeakJump=float(np.linalg.norm(np.diff(b,axis=0),axis=1).max()/max(np.linalg.norm(b,axis=1).max(),1e-10)),final=b[-1].tolist())
    ok=linear['linearTolerancesMet'] and all(r['passed'] and r['countsOK'] for r in rows) and all(x['relativePeakJump']<.5 for x in loads.values())
    out=dict(p,**{'timeHistory':stats,'linear':linear,'maxContinuity':float(abs(flux).max()),'loads':loads,'masks':rows,'passed':ok})
    (root/'control33.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('MASK33',p['surface'],stats,linear,loads, next((r for r in rows if not r['passed']),rows[-1]),ok)
    require(ok,'Moving control rejected')
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(Path('fin30'),float(sys.argv[2]),float(sys.argv[3]))
    else:audit(Path('fin30'))

