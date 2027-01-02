"""Fail-closed per-step review of native motion and local-flow traces."""
from pathlib import Path
import json,sys,csv,re,hashlib
import numpy as np
from gate32 import read,require,numerical
from grid35 import SETS
from case35 import plan
from reference35 import verify as verify_inputs
LIMITS=dict(co=.65,meshCo=.65,gcl=1.e-8,weights=1.e-8,external=.005,interface=.01,
            momentum=.05,localMomentum=.15,continuity=1.e-5,wall=.001,loadJump=.5)

def columns(file):
    with file.open() as s:
        reader=csv.DictReader(s)
        rows=list(reader)
        require(rows and len(set(reader.fieldnames))==len(reader.fieldnames) and all(len(x)==len(reader.fieldnames) and None not in x and None not in x.values() for x in rows),'Empty or malformed '+file.name)
        data={k:np.array([float(x[k]) for x in rows]) for k in reader.fieldnames}
    require(all(np.isfinite(v).all() for v in data.values()),'Nonfinite '+file.name)
    return data

def clock(m,a):
    n=m['steps'];idx=np.arange(1,n+1)
    require(np.array_equal(a['step'],idx) and np.max(abs(a['t']-m.get('start',0.)-idx*m['dt']))<1.e-10 and
            np.max(abs(a['dt']-m['dt']))<1.e-10,'Missing, repeated or mistimed update')
    require(np.all(a['cells']==m['cells']) and np.all(a['calculated']+a['receivers']+a['holes']==m['cells'])
            and min(a['holes'])>0 and min(a['calculated'])>0,'Cell population mismatch')
    for k in ['cells','calculated','receivers','holes','changed','firstBG','secondBG','firstCtl','secondCtl',
              'wrong','miss','wall','invalid','indirect','hostAbsent']:
        require(np.all((a[k]>=0)&(a[k]<=m['cells'])&(a[k]==np.floor(a[k]))),'Invalid cell count '+k)
    require(a['changed'][0]==0 and np.all(a['receivers']>0),'Invalid first state or no receivers')
    for k in ['weightError','linearRms','co','meshCo','gcl','wallLeak','divL1','momDefect','momAbs','pJump','switchJump','uPeak']:
        require(np.all(a[k]>=0),'Invalid magnitude '+k)
    return m.get('start',0.)+idx*m['dt']

def positions(m,data,t,command=None):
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
        a=np.deg2rad(command(m,s,t) if command else s.get('bias',0.)+s['amplitude']*np.sin(s['omega']*t))
        actual=np.column_stack([data[k][sel] for k in 'xyz'])-p
        ang=np.rad2deg(np.arctan2(actual@w,actual@u))
        target=np.outer(np.cos(a),u)+np.outer(np.sin(a),w)+axis*z
        residual=np.linalg.norm(actual-target,axis=1)
        result[name]=dict(minDeg=float(ang.min()),maxDeg=float(ang.max()),maxErrorM=float(residual.max()),
                          reversals=int((np.diff(np.sign(np.diff(np.r_[s.get('bias',0.),ang])))!=0).sum()))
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
        require(v.ndim==2 and v.shape==(len(t),10) and np.isfinite(v).all() and np.allclose(v[:,0],t,atol=1.e-10,rtol=0) and
                np.allclose(v[:,1:4],v[:,4:7]+v[:,7:10],atol=1.e-7,rtol=1.e-5),'Incomplete load history at '+name)
        vec=v[:,1:4]
        late=vec[len(vec)//2:]
        scale=max(float(np.linalg.norm(late,axis=1).max()),1e-10)
        jump=np.linalg.norm(np.diff(late,axis=0),axis=1)
        measured[key]=dict(peakStep=int(np.argmax(np.linalg.norm(vec,axis=1))+1),peak=float(np.linalg.norm(vec,axis=1).max()),latePeak=scale,lateJump=float(jump.max()/scale),
                           lateJumpStep=int(np.argmax(jump)+len(vec)//2+2),last=vec[-1].tolist())
    return measured

def native(log,m,t,a,application=None):
    """Cross-check the live logger against each new native stencil."""
    solver=application or ('overPimpleDyMFoam' if m['water'] else 'moveDynamicMesh')
    require(re.search(r'(?m)^Exec\s*:\s*'+solver+r'\s*$',log),'Wrong application')
    stamps=re.findall(r'(?m)^Time = (\S+)\s*$',log)
    require(len(stamps)==len(t) and np.allclose(np.array(stamps,float),t,rtol=0,atol=1e-10),'Incorrect solver clock')
    require(len(re.findall(r'(?m)^cellVolumeWeight\s*:\s*detected \d+ mesh regions after overset',log))==len(t),
            'Missing volume-weighted stencil update')
    for tag,key in [('calculated','calculated'),('interpolated','receivers'),('hole','holes')]:
        pop=[int(x) for x in re.findall(r'(?m)^[ \t]*'+tag+r'[ \t]*:[ \t]*(\d+)',log)]
        require(np.array_equal(pop,a[key]),'Native mask mismatch for '+key)
    echo=re.findall(r'(?m)^LIVE35 (\d+) t (\S+) receivers (\d+) lost (\d+) wrong (\d+) Co (\S+) net (\S+) transfer (\S+) GCL (\S+)',log)
    require(len(echo)==len(t),'Missing live checkpoint')
    for key,col in zip(('step','t','receivers','miss','wrong','co','externalNet','interfaceNet','gcl'),zip(*echo)):
        require(np.allclose(np.asarray(col,float),a[key],atol=1.e-13,rtol=1.e-10),'Mismatched solver echo for '+key)

def detail(root,m,a):
    """Check the extended role transition and component ledgers when requested."""
    trace=root/'switches35.csv'
    require(trace.is_file(),'No cell-state ledger')
    counts=np.zeros(m['steps'],dtype=int)
    seen=set();lastIndex=-1
    with trace.open() as stream:
        reader=csv.DictReader(stream)
        require(reader.fieldnames==['step','t','cell','zone','from','to','x','y','z','validPair','jump'],'Bad state columns')
        for row in reader:
            j=int(row['step'])-1;c=int(row['cell'])
            require(j>=lastIndex,'Out-of-order switch history')
            if j!=lastIndex:seen.clear()
            lastIndex=j
            require(0<j<m['steps'] and 0<=c<m['cells'] and row['from']!=row['to'] and (j,c) not in seen and
                    abs(float(row['t'])-a['t'][j])<1e-10 and np.isfinite([float(row[k]) for k in ('x','y','z','jump')]).all(),
                    'Invalid cell-state record')
            counts[j]+=1
            seen.add((j,c))
    require(np.array_equal(counts,a['changed']),'Incomplete cell-state trace')
    if not m['water']:return {}
    b=columns(root/'balance35.csv')
    nz=1+len(m['poses']);n=m['steps']
    require(np.array_equal(b['zone'],np.tile(np.arange(nz),n)) and np.array_equal(b['step'],np.repeat(np.arange(1,n+1),nz)),
            'Incomplete zone balance')
    grouped=lambda k:b[k].reshape(n,nz)
    for key,other in [('scale','momScale'),('l1','momAbs'),('net','interfaceNet'),('abs','interfaceAbs')]:
        require(np.allclose(grouped(key).sum(1),a[other],rtol=1e-9,atol=1.e-10),'Component balance mismatch for '+key)
    require(np.allclose(b['out']-b['in'],b['net'],atol=1.e-12) and np.allclose(b['out']+b['in'],b['abs'],atol=1.e-12),
            'Inconsistent component fluxes')
    vec=lambda key:np.stack([grouped(key+ax) for ax in 'XYZ'],axis=-1)
    base=vec('ddt')+vec('conv')+vec('visc')
    norm=lambda x:np.linalg.norm(x.sum(1),axis=-1)
    require(np.allclose(norm(base+vec('grad')),a['momDefect'],rtol=1.e-8,atol=1.e-10),'Momentum sum mismatch')
    require(min(b['nscale'])>0 and min(b['abs'])>0,'Empty component')
    alt=norm(base+vec('normal'))/grouped('nscale').sum(1)
    return dict(peakReconstructedResidual=float(max(alt)),lastReconstructedResidual=float(alt[-1]),
            peakReconstructedL1=float(max(grouped('nl1').sum(1)/grouped('nscale').sum(1))),
            peakByRegion={name:float(max(abs(grouped('net')[:,j])/grouped('abs')[:,j])) for j,name in enumerate(m['ranges'])})

def diagnostics(m,t,a):
    dt=m['dt'];rho=m['rho']
    switched=a['changed']>0
    last=np.arange(len(t))>=len(t)//2
    data=dict(firstSwitch=int(np.flatnonzero(switched)[0]+1) if switched.any() else None,
              switchSteps=int(switched.sum()),peakChanges=int(max(a['changed'])))
    if not m['water']:return data
    data.update(externalKg=float(rho*dt*a['externalNet'].sum()),interfaceKg=float(rho*dt*a['interfaceNet'].sum()),
                absoluteExternalKg=float(rho*dt*abs(a['externalNet']).sum()),absoluteInterfaceKg=float(rho*dt*abs(a['interfaceNet']).sum()),
                volumeDivL1PeakKgS=float(rho*max(a['divL1'])),switchSamples=int((switched&last).sum()))
    for key,numer,denom,limit in [('momentum','momDefect','momScale',LIMITS['momentum']),
            ('localMomentum','momAbs','momScale',LIMITS['localMomentum']),('interface','interfaceNet','interfaceAbs',LIMITS['interface']),
            ('external','externalNet','throughput',LIMITS['external'])]:
        require(np.all(a[denom]>0),'Empty '+key+' balance')
        r=abs(a[numer])/a[denom]
        data[key]=dict(latePeak=float(max(r[last])),last=float(r[-1]),exceedanceSteps=(np.flatnonzero(r>limit)+1).tolist())
    return data

def review(root,extended=False,*,adaptive36=False):
    m=read(root/'case35.json')
    kind=m['kind'];mode=m['mode']
    ref=read(Path('evidence34.json'))['neutral']['mesh']['meshSha256']
    require(m['rho']==1025 and abs(m['nu']-1.1609756097560977e-6)<1.e-17 and m['speed']==1.5,'Changed reference water')
    command=None;application=None
    if adaptive36:
        from case36 import prescription,command
        expected=prescription(kind,mode)
        application=expected['application36']
        require(extended,'Adaptive36 needs complete component budgets')
    else:
        expected=plan(kind,mode,m['refine'])
    require(m['parent']==ref and (adaptive36 or mode in ('crossing','sweep','flow','fixed','deflected','stroke','repeat','quarter','corrected','extra')) and list(m['poses'])==list(SETS[kind]) and not m['solverQualified'],'Wrong source or incomplete pilot')
    verify_inputs(root,m)
    require(all(m[k]==v for k,v in expected.items()),'Motion prescription mismatch')
    require('method cellVolumeWeight; allowHoleDonors false;' in (root/'system/fvSchemes').read_text(),'Wrong interpolation')
    log=(root/'log.solve').read_text()
    require(re.search(r'(?m)^End\s*$',log) and not re.search(r'FOAM FATAL|\b(nan|inf)\b|orphan(s| cells)?\s*:\s*[1-9]',log,re.I),'Unfinished solver or nonfinite state')
    a=columns(root/'live35.csv')
    t=clock(m,a);n=len(t)
    native(log,m,t,a,application)
    checks={}
    def test(tag,ok):checks[tag]=bool(ok)
    out=dict(kind=kind,mode=mode,dt=m['dt'],steps=n,seconds=float(t[-1]-m.get('start',0.)),parent=m['parent'],digest=m['digest'],
             cells=m['cells'],limits=LIMITS,checks=checks,solverQualified=False,passed=False)
    out['diagnostics']=diagnostics(m,t,a)
    if extended or (root/'switches35.csv').exists():
        out['componentCheck']=detail(root,m,a)
    out['quality']=meshcheck(m,(root/'log.mesh').read_text())
    out['motion']=positions(m,columns(root/'positions35.csv'),t,command)
    def follows(r):
        if r['maxErrorM']>1e-8:return False
        if adaptive36 and mode in ('ramp','conserve','matched','condition'):return r['maxDeg']-r['minDeg']>1.e-9 and r['reversals']==0
        if mode=='crossing':return r['minDeg']<-.1 and r['maxDeg']>.1
        if mode=='fixed':return max(abs(r['minDeg']),abs(r['maxDeg']))<1e-8
        if mode in ('quarter','corrected','extra'):return r['reversals']==0 and 0<r['minDeg']<r['maxDeg'] and abs(r['maxDeg']-m['poses'][next(iter(m['poses']))]['amplitude'])<1e-9
        if mode=='deflected':
            return min(abs(r['minDeg']),abs(r['maxDeg']))>=4.95 and r['maxDeg']-r['minDeg']>.03 and r['reversals']==0
        return r['reversals']>=2
    test('hinges',all(follows(r) for r in out['motion'].values()))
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
        extra=expected['pressurePasses'] if adaptive36 else {'corrected':2,'extra':5}.get(mode,0)
        require(f'nNonOrthogonalCorrectors {extra};' in (root/'system/fvSolution').read_text(),'Wrong pressure setup')
        linear=flow['linear']=numerical(log,n,nonorthogonal=extra)
        if extended:
            require((root/'courant35.csv').exists(),'Missing Courant-by-role trace')
            test('regionalFlux',max(out['componentCheck']['peakByRegion'].values())<=LIMITS['interface'])
        errs=np.asarray([float(x) for x in re.findall(r'global = ([^,]+), cumulative',log)])
        require(len(errs)==2*n and np.isfinite(errs).all(),'Incomplete continuity trace')
        flow['maxGlobalContinuity']=float(max(abs(errs)))
        test('linear',linear['linearTolerancesMet'])
        test('continuity',flow['maxGlobalContinuity']<LIMITS['continuity'])
        flow['maxCo']=float(max(linear['peakCourant'],a['co'].max()))
        if (root/'courant35.csv').exists():
            table=columns(root/'courant35.csv')
            require(np.array_equal(table['step'],np.repeat(np.arange(1,n+1),6)) and np.array_equal(table['method'],np.tile([0,1],3*n))
                and np.array_equal(table['role'],np.tile([0,0,1,1,2,2],n)) and min(table['volume'])>0 and min(table['co'])>=0,
                'Incomplete Courant table')
            require(np.allclose(np.max(table['co'].reshape(n,6)[:,[0,2]],1),a['co'],atol=1.e-12),'Wrong peak active Courant')
            ids=np.load(root/'parent35.npz')['ids']
            flow['coPeaks']={}
            for j,name in enumerate(['calcRaw','calcSurfaceSum','receiverRaw','receiverSurfaceSum','holeRaw','holeSurfaceSum']):
                i=int(np.argmax(table['co'][j::6])*6+j)
                flow['coPeaks'][name]=dict(parentCell=int(ids[int(table['cell'][i])]),**{k:float(v[i]) for k,v in table.items()})
            flow['maxCo']=max(flow['maxCo'],float(table['co'].max()))
            # The pinned solver prints the next Courant value before stepping.
            # Check the factor against every overlapping record before using
            # a terminal estimate. Never replace a larger solver value.
            observed=np.array([float(x) for x in re.findall(r'Courant Number mean: .*?max:\s+(\S+)',log)])
            projected=2*table['co'].reshape(n,6)[:,1::2].max(axis=1)
            require(len(observed)==n+1 and np.allclose(observed[2:],projected[:-1],rtol=1e-8,atol=1e-12),
                    'Native Courant operator does not match the step log')
            flow['terminalCourantCheck']=float(projected[-1])
            flow['maxCo']=max(flow['maxCo'],float(projected[-1]))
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
        if mode=='repeat':
            half=n//2
            cycle={}
            for k in ['momDefect','momAbs','externalNet','interfaceNet','pJump','uPeak','co']:
                denom={'momDefect':'momScale','momAbs':'momScale','externalNet':'throughput','interfaceNet':'interfaceAbs'}.get(k)
                data=abs(a[k])/a[denom] if denom else abs(a[k])
                cycle[k]=[float(max(data[:half])),float(max(data[half:]))]
            for name in m['poses']:
                for field in ['force','moment']:
                    lines=(root/'postProcessing'/(name+'Load')/'0'/(field+'.dat')).read_text().splitlines()
                    x=np.array([[float(v) for v in l.split()[1:4]] for l in lines if l and not l.startswith('#')])
                    d=np.linalg.norm(x[half:]-x[:half],axis=1)
                    scale=np.linalg.norm(x[half:],axis=1).max()
                    cycle[name+'_'+field]=dict(relativeRMS=float(np.sqrt(np.mean(d**2))/max(scale,1.e-10)),worstIndex=int(d.argmax()+1))
            flow['cycles']=cycle
    out['passed']=all(checks.values())
    return out

if __name__=='__main__':
    root=Path(sys.argv[1] if len(sys.argv)>1 else 'moving35')
    try:
        result=review(root,extended=True)
    except Exception as exc:
        result=dict(passed=False,solverQualified=False,error=str(exc))
        if root.exists():(root/'audit35.json').write_text(json.dumps(result,indent=2))
        raise
    (root/'audit35.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('AUDIT35',result['kind'],result['mode'],result['passed'],result['checks'],result['faults'])
    require(result['passed'],'Motion commissioning rejected')
