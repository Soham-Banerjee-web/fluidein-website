"""Recompute each isolated junction result before allowing the hybrid mesh gate."""
from pathlib import Path
import json, math, re, sys

EXPECTED={(-5,False),(0,True),(5,False)}
PLAN='root24'
STEPS=32

def require(ok,why):
    if not ok:raise ValueError(why)

def read(p):
    return json.loads(p.read_text())

def numerical(log,steps=STEPS,*,nonorthogonal=0):
    """Audit every pressure pass, including optional non-orthogonal corrections."""
    require(nonorthogonal in (0,2,5),'Unsupported pressure configuration')
    blocks=re.split(r'(?m)^Time = [^\n]+$',log)
    co=[float(x) for x in re.findall(r'Courant Number mean: .*?max:\s+(\S+)',log)]
    require(len(blocks)==steps+1 and len(co)>=steps and all(math.isfinite(x) for x in co),
            'Incomplete Courant trace')
    misses=[];peak={};iterations={}
    for k,block in enumerate(blocks[1:],1):
        for field,tol,n in [('p',1e-7,2*(1+nonorthogonal)),('Ux',1e-8,1),('Uy',1e-8,1),('Uz',1e-8,1)]:
            rows=re.findall(r'Solving for '+field+r', .*?Final residual = (\S+), No Iterations (\d+)',block)
            require(len(rows)==n,'Incomplete linear solver history at step '+str(k))
            for j,(raw,it) in enumerate(rows,1):
                residual=float(raw)
                require(math.isfinite(residual) and residual>=0,'Non-finite residual')
                peak[field]=max(peak.get(field,0.),residual)
                iterations[field]=max(iterations.get(field,0),int(it))
                if residual>tol:misses.append(dict(step=k,field=field,iteration=int(it),corrector=j,residual=residual))
    return dict(peakCourant=max(co),peakFinalResidual=peak,peakIterations=iterations,
                missedLinearTolerance=misses,linearTolerancesMet=not misses)

def solver(d,stage):
    prefix=stage=='prefix'
    report=numerical((d/('log.prefix' if prefix else 'log.solve')).read_text(),1 if prefix else STEPS)
    (d/('linear32-'+stage+'.json')).write_text(json.dumps(report,indent=2,allow_nan=False))
    print('LINEAR32',stage,report)
    if not report['linearTolerancesMet']:raise SystemExit('Linear solve missed tolerance')
    return report

def check_case(d):
    import audit31,prefix31,mask32
    p=read(d/'pilot.json')
    f=p['frame']
    require(p['surface']=='junction' and p['plan']==PLAN and p['steps']==STEPS and
            type(p['moving']) is bool and (p['angle'],p['moving']) in EXPECTED,'Wrong test or model')
    require(p['vehicleQualified'] is False and f['hingeSource']=='condition.json/hinges/part_rudder'
            and f['axis']==[0,0,1] and f['inflow']==[-1.5,0,0] and f['speed']==1.5
            and min(f['rho'],f['nu'],f['neutralStlClearanceM'])>0,'Inconsistent benchmark metadata')
    require(len(f['hingeLocalM'])==len(f['hingeBodyM'])==len(f['meshOriginBodyM'])==3 and
            all(math.isclose(u+v,w,abs_tol=1e-10) for u,v,w in zip(
                f['hingeLocalM'],f['meshOriginBodyM'],f['hingeBodyM'])),'Inconsistent hinge coordinates')
    g=read(d/'physical32.json')
    clear=g['initialToEndClearanceM']
    require(g['plan']==PLAN and g['frame']==f and g['solidWallMoved'] is False and
            g['volume']['invalid']==0 and g['volume']['cells']==p['cells']-p['backgroundCells']
            and g['fringeColumns']*6==g['volume']['cells'] and g['radialLayers']==6 and
            len(clear)==(3 if p['moving'] else 1) and all(math.isfinite(x) and x>=.002 for x in clear),
            'Missing physical clearance or invalid volume')
    native=(d/'log.mesh').read_text()
    require(re.search(r'(?m)^Mesh OK\.\s*$',native) and not re.search(r'Failed \d+ mesh checks|FOAM FATAL',native)
            and int(re.search(r'(?m)^\s*cells:\s*(\d+)',native)[1])==p['cells'],'Native mesh check failed')
    # Observations must have been present at the time of the original job.
    for path,key in [('preflight31','firstStepPassed'),('mask32-prefix','allPassed'),('mask32','allPassed'),('audit31','extendedPassed')]:
        require(read(d/(path+'.json'))[key] is True,'Original job rejected '+path)
    prefix31.parse(d)
    mask32.scan(d,True)
    rows=mask32.scan(d)['rows']
    audit31.audit(d)
    q=read(d/'audit31.json')
    require(len(rows)==STEPS and all(r['shellColumns']==g['fringeColumns'] and r['passed'] for r in rows),
            'Incomplete overlap history')
    return dict(numerical=numerical((d/"log.solve").read_text()),angle=p['angle'],moving=p['moving'],plan=PLAN,model=f,steps=len(rows),cells=p['cells'],
                minClearanceMM=1000*min(clear),minLiveGapLayers=min(r['minLiveGapLayers'] for r in rows),
                minSolvedGapLayers=min(r['minSolvedGapLayers'] for r in rows),
                maxCutOuterCells=max(r['cutOuterCells'] for r in rows),
                minBackgroundTransfers=min(r['backgroundReceivers'] for r in rows),
                minShellTransfers=min(r['shellReceivers'] for r in rows),
                maxAbsGlobalContinuity=max(map(abs,q['globalContinuity'])),
                jump={k:v['relativePeakJump'] for k,v in q['traces'].items()},
                startupPassed=True,performanceQualified=False)

def complete(rows):
    return (len(rows)==len(EXPECTED) and
            {(r['angle'],r['moving']) for r in rows if r['startupPassed'] is True and
              r['steps']==STEPS and r['plan']==PLAN}==EXPECTED and
            all(r['model']==rows[0]['model'] for r in rows))

def overlap(root,out):
    rows=[];issues=[]
    for p in sorted(root.rglob('pilot.json')):
        try:rows.append(check_case(p.parent))
        except (Exception,SystemExit) as e:issues.append([p.parent.name,str(e) or type(e).__name__])
    ok=complete(rows) and not issues
    linear=ok and all(r['numerical']['linearTolerancesMet'] for r in rows)
    result=dict(junctionStartupPassed=ok,junctionLinearTolerancesMet=linear,results=rows,issues=issues,
                missing=sorted(EXPECTED-{(r['angle'],r['moving']) for r in rows}),
                allowFullMeshCommissioning=False,allowFullAuvSolver=False,
                scope='Only a 3.2 ms laminar startup. No donor-weight, mesh, time or experimental convergence claim.')
    out.write_text(json.dumps(result,indent=2,allow_nan=False))
    if not ok:raise SystemExit('HOLD: missing or rejected junction evidence')
    if not linear:raise SystemExit('HOLD: junction pressure or velocity tolerance exceeded')
    return result

def combine(root,proof,out):
    import gate30
    # Never let an incomplete intermediate report grant permission to commission.
    base=out.with_name('baseline-only.json')
    try:gate30.review(root,base)
    except SystemExit:pass
    q=read(base)
    report=read(proof) if proof.is_file() else {}
    q['junctionStartupPassed']=bool(report.get('junctionStartupPassed') is True and
        not report.get('issues') and complete(report.get('results',[])))
    q['junctionLinearTolerancesMet']=q['junctionStartupPassed'] and all(
        r['numerical']['linearTolerancesMet'] is True for r in report['results'])
    q['allowFullMeshCommissioning']=bool(q['junctionLinearTolerancesMet'] and q['allowFullMeshCommissioning']
        and q['isolatedPilots']['overset'] and q['selectedBackend'] in ('tetgen-160','tetgen-160-doubleY'))
    q['allowFullAuvSolver']=False
    q['scope']='Component tests, live junction, native tutorial and an independently qualified hybrid builder are all required before full mesh commissioning.'
    out.write_text(json.dumps(q,indent=2,allow_nan=False))
    if not q['allowFullMeshCommissioning']:raise SystemExit('HOLD: commissioning prerequisites incomplete')

if __name__=='__main__':
    action,*args=sys.argv[1:]
    if action in ('prefix','full'):solver(Path('fin30'),action)
    else:{'overlap':overlap,'combine':combine}[action](*map(Path,args))

