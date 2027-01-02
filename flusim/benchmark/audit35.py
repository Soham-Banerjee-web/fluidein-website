"""Fail-closed per-step review of native motion and local-flow traces."""
from pathlib import Path
import json,sys,csv,re,hashlib
import numpy as np
from gate32 import read,require,numerical
from grid35 import SETS
from case35 import plan
LIMITS=dict(co=.65,meshCo=.65,gcl=1.e-8,weights=1.e-8,external=.005,interface=.01,
            momentum=.05,localMomentum=.15,continuity=1.e-5,wall=.001,loadJump=.5)

def columns(file):
    with file.open() as s:
        reader=csv.DictReader(s)
        rows=list(reader)
        require(rows and all(len(x)==len(reader.fieldnames) and None not in x for x in rows),'Empty or malformed '+file.name)
        data={k:np.array([float(x[k]) for x in rows]) for k in reader.fieldnames}
    require(all(np.isfinite(v).all() for v in data.values()),'Nonfinite '+file.name)
    return data

def clock(m,a):
    n=m['steps'];idx=np.arange(1,n+1)
    require(np.array_equal(a['step'],idx) and np.max(abs(a['t']-idx*m['dt']))<1.e-10 and
            np.max(abs(a['dt']-m['dt']))<1.e-10,'Missing, repeated or mistimed update')
    require(np.all(a['cells']==m['cells']) and np.all(a['calculated']+a['receivers']+a['holes']==m['cells'])
            and min(a['holes'])>0 and min(a['calculated'])>0,'Cell population mismatch')
    return idx*m['dt']

def positions(m,data,t):
    result={}
    require(len(data['t'])==len(t)*len(m['poses']),'Missing hinge positions')
    for j,(name,s) in enumerate(m['poses'].items(),1):
        ref=m['markers'][name]
        sel=data['zone']==j
        require(np.array_equal(data['step'][sel],np.arange(1,len(t)+1)) and
                np.max(abs(data['t'][sel]-t))<1e-10 and np.all(data['point'][sel]==ref['point']),'Wrong probe index')
        axis=np.asarray(ref['axis']);p=np.asarray(ref['pivot']);v=np.asarray(ref['neutral'])-p
        require(abs(np.linalg.norm(axis)-1)<1e-10,'Invalid hinge axis')
        z=v@axis
        u=v-axis*z
        w=np.cross(axis,u)
        a=np.deg2rad(s['amplitude']*np.sin(s['omega']*t))
        actual=np.column_stack([data[k][sel] for k in 'xyz'])-p
        ang=np.rad2deg(np.arctan2(actual@w,actual@u))
        target=np.outer(np.cos(a),u)+np.outer(np.sin(a),w)+axis*z
        residual=np.linalg.norm(actual-target,axis=1)
        result[name]=dict(minDeg=float(ang.min()),maxDeg=float(ang.max()),maxErrorM=float(residual.max()),
                          reversals=int((np.diff(np.sign(np.diff(np.r_[0.,ang])))!=0).sum()))
    return result

def meshcheck(m,log):
    require('Mesh OK.' in log and re.search(r'(?m)^End\s*$',log) and not re.search(r'FOAM FATAL|Failed \d+ mesh checks',log),'Unfinished mesh check')
    def value(token):
        r=re.search(re.escape(token)+r'\s*([+0-9.eE-]+)',log)
        require(r is not None and np.isfinite(float(r[1])),'Missing '+token)
        return float(r[1])
    quality=dict(regions=value('Number of regions:'),skew=value('Max skewness ='),nonOrthogonality=value('Mesh non-orthogonality Max:'),
                 determinant=value('Cell determinant (wellposedness) : minimum:'),weight=value('Face interpolation weight : minimum:'),
                 ratio=value('Face volume ratio : minimum:'))
    require(quality['regions']==1+len(m['poses']) and re.search(r'(?m)^\s*hexahedra:\s*'+str(m['cells'])+r'\s*$',log),'Mesh size or region count changed')
    require(quality['nonOrthogonality']<=65 and quality['skew']<=4 and quality['determinant']>=.001 and
            quality['weight']>=.05 and quality['ratio']>=.01 and not re.search(r'There are [1-9]\d* faces with (concave angles|ratio between projected)',log),'Failed strict mesh criteria')
    return quality

def loads(root,name,t):
    measured={}
    for key in ('force','moment'):
        file=root/'postProcessing'/(name+'Load')/'0'/(key+'.dat')
        v=np.array([[float(x) for x in l.replace('(',' ').replace(')',' ').split()] for l in file.read_text().splitlines() if l and not l.startswith('#')])
        require(len(v)==len(t) and np.isfinite(v).all() and np.allclose(v[:,0],t,atol=1.e-10,rtol=0) and
                np.allclose(v[:,1:4],v[:,4:7]+v[:,7:10],atol=1.e-7,rtol=1.e-5),'Incomplete load history at '+name)
        vec=v[:,1:4]
        late=vec[len(vec)//2:]
        scale=max(float(np.linalg.norm(late,axis=1).max()),1e-10)
        jump=np.linalg.norm(np.diff(late,axis=0),axis=1)
        measured[key]=dict(peak=float(np.linalg.norm(vec,axis=1).max()),latePeak=scale,lateJump=float(jump.max()/scale),
                           lateJumpStep=int(np.argmax(jump)+len(vec)//2+2),last=vec[-1].tolist())
    return measured

def review(root):
    m=read(root/'case35.json')
    kind=m['kind'];mode=m['mode']
    ref=read(Path('evidence34.json'))['neutral']['mesh']['meshSha256']
    require(m['parent']==ref and mode in ('sweep','flow','fixed') and list(m['poses'])==list(SETS[kind]) and not m['solverQualified'],'Wrong source or incomplete pilot')
    expected=plan(kind,mode,m['refine'])
    require(all(m[k]==v for k,v in expected.items()),'Motion prescription mismatch')
    require('method cellVolumeWeight; allowHoleDonors false;' in (root/'system/fvSchemes').read_text(),'Wrong interpolation')
    log=(root/'log.solve').read_text()
    require(re.search(r'(?m)^End\s*$',log) and not re.search(r'FOAM FATAL|\b(nan|inf)\b|orphan(s| cells)?\s*:\s*[1-9]',log,re.I),'Unfinished solver or nonfinite state')
    a=columns(root/'live35.csv')
    t=clock(m,a);n=len(t)
    checks={}
    def test(tag,ok):checks[tag]=bool(ok)
    out=dict(kind=kind,mode=mode,dt=m['dt'],steps=n,seconds=float(t[-1]),parent=m['parent'],digest=m['digest'],
             cells=m['cells'],limits=LIMITS,checks=checks,solverQualified=False,passed=False)
    out['quality']=meshcheck(m,(root/'log.mesh').read_text())
    out['motion']=positions(m,columns(root/'positions35.csv'),t)
    test('hinges',all(r['maxErrorM']<=1e-8 and (r['reversals']>=2 if mode!='fixed' else max(abs(r['minDeg']),abs(r['maxDeg']))<1e-8) for r in out['motion'].values()))
    rings=['firstBG','secondBG','firstCtl','secondCtl']
    test('bothLayers',all(min(a[k])>0 for k in rings) and np.array_equal(a['firstCtl'],a['secondCtl']) and
         np.array_equal(a['firstBG']+a['firstCtl'],a['receivers']))
    faults=['miss','wrong','wall','invalid','indirect','hostAbsent']
    out['faults']={k:int(a[k].sum()) for k in faults}
    out['checksByLayer']={k:int(a[k].sum()) for k in rings}
    out['receiverRows']=int(a['receivers'].sum())
    out['changedStates']=int(a['changed'].sum())
    out['maxWeightError']=float(a['weightError'].max())
    out['maxLinearRmsMm']=float(1000*a['linearRms'].max())
    out['peakGCL']=float(max(abs(a['gcl'])))
    out['peakMeshCo']=float(a['meshCo'].max())
    with (root/'cells35.csv').open() as stream:
        bad=list(csv.DictReader(stream))
    test('fullTrace',len(bad)==sum(out['faults'].values()))
    if bad:
        ids=np.load(root/'parent35.npz')['ids']
        with (root/'parentFailures35.csv').open('w',newline='') as stream:
            writer=csv.DictWriter(stream,fieldnames=['parentCell',*bad[0]])
            writer.writeheader()
            for d in bad:writer.writerow(dict(parentCell=int(ids[int(d['cell'])]),**d))
    test('noDonorFaults',not bad and not any(out['faults'].values()))
    test('constantField',out['maxWeightError']<=LIMITS['weights'])
    test('geometricConservation',out['peakGCL']<=LIMITS['gcl'])
    if m['water']:
        flow=out['flow']={}
        linear=flow['linear']=numerical(log,n)
        errs=np.asarray([float(x) for x in re.findall(r'global = ([^,]+), cumulative',log)])
        require(len(errs)==2*n and np.isfinite(errs).all(),'Incomplete continuity trace')
        flow['maxGlobalContinuity']=float(max(abs(errs)))
        test('linear',linear['linearTolerancesMet'])
        test('continuity',flow['maxGlobalContinuity']<LIMITS['continuity'])
        flow['maxCo']=float(max(linear['peakCourant'],a['co'].max()))
        test('timeStep',flow['maxCo']<=LIMITS['co'] and out['peakMeshCo']<=LIMITS['meshCo'])
        require(all(min(a[k])>0 for k in ('throughput','interfaceAbs','momScale')),'Empty flow/momentum histories')
        for tag,num,den in [('external','externalNet','throughput'),('interface','interfaceNet','interfaceAbs'),
                            ('momentum','momDefect','momScale'),('localMomentum','momAbs','momScale'),('wall','wallLeak','throughput')]:
            ratio=abs(a[num])/a[den]
            flow[tag]=dict(peak=float(ratio.max()),worstStep=int(np.argmax(ratio)+1),mean=float(ratio.mean()))
            test(tag,ratio.max()<=LIMITS[tag])
        flow.update(peakSpeed=float(a['uPeak'].max()),maxPressurePa=float(max(abs(a['pMax']).max(),abs(a['pMin']).max())*m['rho']),
                    maxBoundaryImbalanceKgS=float(max(abs(a['externalNet']))*m['rho']),
                    maxInterfaceImbalanceKgS=float(max(abs(a['interfaceNet']))*m['rho']),
                    maxMomentumResidualN=float(max(a['momDefect'])*m['rho']))
        jump=a['pJump'][n//2:]
        lim=max(10*float(np.median(jump)),m['speed']**2)
        flow['pressureJumps']=dict(peakPa=float(a['pJump'].max()*m['rho']),latePeakPa=float(jump.max()*m['rho']),
                   switchedPeakPa=float(a['switchJump'].max()*m['rho']),lateLimitPa=lim*m['rho'])
        test('pressure',jump.max()<=lim)
        flow['loads']={k:loads(root,k,t) for k in m['poses']}
        test('loads',all(v['lateJump']<=LIMITS['loadJump'] for h in flow['loads'].values() for v in h.values()))
    out['passed']=all(checks.values())
    return out

if __name__=='__main__':
    root=Path(sys.argv[1] if len(sys.argv)>1 else 'moving35')
    try:
        result=review(root)
    except Exception as exc:
        result=dict(passed=False,solverQualified=False,error=str(exc))
        if root.exists():(root/'audit35.json').write_text(json.dumps(result,indent=2))
        raise
    (root/'audit35.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('AUDIT35',result['kind'],result['mode'],result['passed'],result['checks'],result['faults'])
    require(result['passed'],'Motion commissioning rejected')
