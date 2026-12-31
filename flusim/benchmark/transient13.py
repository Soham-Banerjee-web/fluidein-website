#!/usr/bin/env python3
"""Flusim 1.3 | transient powered assembly, OpenCFD v2606, serial Linux runner."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import zipfile
import foamcase
from foamcase import require, scalar
import sweep
import grid_sweep as gs
import gap_refine
import rotor13
import wall13
import time_history13 as history

SCHEMA = 'flusim.transient.v1'
TOOLS = ('surfaceCheck','blockMesh','snappyHexMesh','checkMesh','topoSet','pimpleFoam','wmake')

def replace(text, old, new):
    require(text.count(old)==1, 'Expected exactly one '+old+' in the OpenFOAM template')
    return text.replace(old,new)

def timing(job, row, rotor, turns, warmup=None, steps_per_pass=32):
    require(type(turns) is int and turns in range(4,65,2),'Choose 4–64 full turns, even')
    require(type(steps_per_pass) is int and 24<=steps_per_pass<=256,'Use 24–256 steps per blade passage')
    hz = row['rpm']/60
    require(hz>0 and row['speed']>0, 'Positive RPM and inflow are required')
    # One transit from the nose through the last wake station, plus margin.
    recommended=math.ceil(4*job['length']*hz/row['speed']+rotor['rampTurns'])
    if warmup is None:warmup=recommended
    require(type(warmup) is int and max(2,rotor['rampTurns'])<=warmup<=5000,
            'Use 2–5000 warm-up turns, at least the source ramp. Inspect the flow speed and RPM.')
    cap=min(rotor['maxDeltaT'],1/(steps_per_pass*rotor['bladePassHz']))
    return dict(shaftHz=hz,bladePassHz=rotor['bladePassHz'],warmupTurns=warmup,
                recommendedWarmupTurns=recommended,turns=turns,stepsPerPass=steps_per_pass,
                start=warmup/hz,end=(warmup+turns)/hz,maxDeltaT=cap,maxCo=.55,
                minimumSteps=math.ceil((warmup+turns)/(hz*cap)-1e-8))

def pimple(case, clock):
    control=case/'system/controlDict'
    src=control.read_text()
    functions=src[src.index('functions'):]
    functions,n=re.subn(r'((?:execute|write)Interval\s+)\d+;',r'\g<1>1;',functions)
    require(n>=4, 'Incomplete force, wake or wall dictionary')
    functions=replace(functions,'log true;','log false;\n        writePrecision 12;')
    functions=replace(functions,'type probes;', 'type probes;\n        writePrecision 12;')
    # Log every sample of the monitors, retain just two field snapshots.
    foamcase.write(control,f"""
application pimpleFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {scalar(clock['end'])};
deltaT {scalar(clock['maxDeltaT']/100)};
adjustTimeStep yes;
maxCo {scalar(clock['maxCo'])};
maxDeltaT {scalar(clock['maxDeltaT'])};
writeControl adjustableRunTime;
writeInterval {scalar(clock['end']/2)};
purgeWrite 2;
writeFormat ascii;
writePrecision 12;
writeCompression off;
timeFormat general;
timePrecision 12;
runTimeModifiable false;
{functions}
""")
    schemes=case/'system/fvSchemes'
    text=replace(schemes.read_text(),'default steadyState;', 'default backward;')
    text=text.replace('bounded Gauss ','Gauss ')
    schemes.write_text(text)
    foamcase.write(case/'system/fvSolution',"""
solvers
{
    p
    {
        solver GAMG;
        tolerance 1e-8;
        relTol 0.02;
        smoother GaussSeidel;
    }
    pFinal
    {
        $p;
        relTol 0;
    }
    "(U|k|omega)"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-9;
        relTol 0.02;
    }
    "(U|k|omega)Final"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-9;
        relTol 0;
    }
}
PIMPLE
{
    momentumPredictor yes;
    nOuterCorrectors 2;
    nCorrectors 2;
    nNonOrthogonalCorrectors 1;
    turbOnFinalIterOnly true;
}
relaxationFactors { equations { ".*" 1; } }
""")

def prepare(case,inputs,row,grid,args,finer_time=False):
    job,study,blobs,geom=inputs
    require(row['rpm']>0, 'Select a powered row for the rotating source')
    case.mkdir(parents=True,exist_ok=False)
    m=sweep.prepare(case,job,study,blobs,geom,row,grid,1000)
    if m['hinges']:gap_refine.apply(case,m,args.gap_cells)
    opts=dict(target_yplus=1.,layers=14,growth=1.2) if args.wall=='resolved' else dict(target_yplus=48.,layers=5,growth=1.15)
    wall13.apply(case,m,job,row,**opts)
    rotor=rotor13.apply(case,job,study,row,m,kq=args.kq,blades=args.blades,direction=args.direction)
    clock=timing(job,row,rotor,args.turns,args.warmup,args.steps_per_pass)
    if finer_time:
        clock.update(maxDeltaT=clock['maxDeltaT']/2,maxCo=clock['maxCo']/2,
                     minimumSteps=math.ceil(2*clock['end']/clock['maxDeltaT']-1.e-8),
                     stepsPerPass=2*clock['stepsPerPass'])
    # Sample off-axis at the rotor and in the far wake. Probe locations
    # follow the tilted shaft. Missing cells invalidate the trace.
    radius=rotor['radiusM']
    ring=[]
    for aft in (1.4,3.0):
        for e,sgn in [('port',1),('up',1),('port',-1),('up',-1)]:
            ring.append([x-radius*aft*d+sgn*.6*radius*y for x,d,y in
                         zip(rotor['centre'],rotor['axis'],rotor[e])])
    path=case/'system/controlDict'
    tail=foamcase.vector(m['wakePositions'][-1])
    path.write_text(replace(path.read_text(),tail,tail+'\n        '+'\n        '.join(map(foamcase.vector,ring))))
    m['wakePositions'].extend(ring)
    pimple(case,clock)
    m.update(schema=SCHEMA,condition=row,rotor13=rotor,timing=clock,
             archiveSha256=args.archive_hash,jobId=job['jobId'],hullSha256=job['stlSha256'],
             grid=grid,kinematicViscosity=job['nu'],density=job['rho'],hullLength=job['length'],
             reference='FLU, hull centre, wetted loads only')
    sweep.save(case/'condition.json',m)
    return m

def targets(study,index,paired):
    require(1<=index<=len(study['conditions']), 'Row numbers start at 1. Check sweep.json')
    row=study['conditions'][index-1]
    require(row['rpm']>0,'Choose a row with positive RPM')
    result={'selected':dict(row)}
    if paired and any(row[k] for k in gs.CONTROLS):
        result['trim']={**row,**dict.fromkeys(gs.CONTROLS,0)}
    return result

def solve(case,meta,timeout):
    def run(name,*args):
        return sweep.execute(case,timeout,name,*args)
    stl='assembly' if len(meta['patches'])>1 else 'hull'
    surface=run('surfaceCheck','-checkSelfIntersection',f'constant/triSurface/{stl}.stl')
    require('Surface is closed' in surface and 'Surface is not self-intersecting' in surface,
            'Failed surface check. Check overlap and angles.')
    run('blockMesh')
    snappy=run('snappyHexMesh','-overwrite')
    check=run('checkMesh')
    mesh=sweep.mesh_quality(check,(case/'constant/polyMesh/boundary').read_text(),meta)
    wall13.check_attainment(snappy,mesh)
    # Compare topology, patch definitions and coordinates in time refinements.
    h=hashlib.sha256()
    for name in ('points','faces','owner','neighbour','boundary'):
        path=case/'constant/polyMesh'/name
        with path.open('rb') as binary:
            for chunk in iter(lambda:binary.read(1024*1024),b''):h.update(chunk)
    mesh['meshSha256']=h.hexdigest()
    sweep.save(case/'mesh.json',mesh)
    run('topoSet')
    log=run('pimpleFoam')
    result=history.reduce_case(case,meta,mesh,log)
    result['meshSha256']=mesh['meshSha256']
    sweep.save(case/'transient.json',result)
    return result

def compare(a,b,temporal=False):
    require(a.keys()==b.keys() and 'selected' in a,'Mismatched trim rows')
    issues=[]
    changes={}
    def test(name,x,y,overall=False):
        checks=gs.axis_checks(x,y)
        d={k:gs.relative(x[k],y[k]) for k in gs.ABS_LIMIT}
        changes[name]={**d,'failedAxes':checks['failed']}
        if checks['failed'] or (overall and any(v is None or v>.05 for v in d.values())):
            issues.append(name+' loads')
    for key in a:
        x,y=a[key],b[key]
        require(x['condition']==y['condition'] and x['archiveSha256']==y['archiveSha256']
                and x['rotor']==y['rotor'],'Mismatched transient inputs')
        if temporal:
            u,v=x['timing'],y['timing']
            require(x['cells']==y['cells'] and x['meshSha256']==y['meshSha256'] and
                    all(u[k]==v[k] for k in ('start','end','turns','warmupTurns')) and
                    v['maxDeltaT']==u['maxDeltaT']/2 and v['maxCo']==u['maxCo']/2,
                    'Expected the same mesh and physical window with halved time limits')
            if y['sourceAudit']['steps']<1.6*x['sourceAudit']['steps']:
                issues.append(key+' insufficient actual time refinement')
        else:
            require(x['timing']==y['timing'],'Mismatched time controls')
            require(x['cells']<y['cells'],'Grid count did not increase')
        if not (x['screenPassed'] and y['screenPassed']):issues.append(key+' individual case checks')
        require(x['loads'].keys()==y['loads'].keys(),'Mismatched components')
        for part in x['loads']:
            first,second=x['loads'][part],y['loads'][part]
            test(key+'/'+part,first,second,part=='total')
            if 'forceNStats' in first:
                for field,atol in gs.ABS_LIMIT.items():
                    for a1,b1 in zip(first[field+'Stats'],second[field+'Stats']):
                        if any(abs(a1[v]-b1[v])>atol+.05*abs(b1[v]) for v in ('rms','bpfAmplitude')):
                            issues.append(key+'/'+part+' '+field+' fluctuations')
                            break
                if 'hingeStats' in first and any(abs(first['hingeStats'][v]-second['hingeStats'][v])>
                        .002+.05*abs(second['hingeStats'][v]) for v in ('rms','bpfAmplitude')):
                    issues.append(key+'/'+part+' hinge fluctuations')
        require(len(x['wake'])==len(y['wake'])>0,'Missing wake probes')
        for i,(l,r) in enumerate(zip(x['wake'],y['wake'])):
            speed=x['condition']['speed']
            if (math.dist(l['meanU'],r['meanU'])>.02*speed or
                abs(l['axial']['rms']-r['axial']['rms'])>.02*speed or
                abs(l['axial']['bpfAmplitude']-r['axial']['bpfAmplitude'])>.02*speed or
                abs(l['turbulenceIntensity']-r['turbulenceIntensity'])>.01):
                issues.append(key+' wake '+str(i))
    if 'trim' in a:
        for part in a['selected']['loads']:
            def diff(g):return gs.increments(g['selected']['loads'][part],g['trim']['loads'][part])
            test('increment/'+part,diff(a),diff(b),part=='total')
    return dict(passed=not issues,issues=issues,relativeChanges=changes)

def execute(args):
    inputs=sweep.read_sweep(args.archive)
    args.archive_hash=hashlib.sha256(args.archive.read_bytes()).hexdigest()
    poses=targets(inputs[1],args.row,not args.single)
    plan=gs.ORDER[gs.ORDER.index(args.grid):] if args.refine else [args.grid]
    require(not args.refine or len(plan)>=3,'Start automatic refinement at pilot or standard')
    require(not args.refine or not args.single,'Use matched neutral rows for grid refinement')
    require(60<=args.timeout<=604800,'Timeout must be between 60 s and 7 days')
    if not args.prepare:
        missing=[tool for tool in TOOLS if not shutil.which(tool)]
        require(not missing,'Source OpenCFD v2606 first. Missing '+', '.join(missing))
        require(os.environ.get('WM_PROJECT_VERSION','').lstrip('v')=='2606','Use OpenCFD OpenFOAM v2606')
        require(not hasattr(os,'geteuid') or os.geteuid()!=0,'Run coded source as a non-root user')
    args.out.mkdir(parents=True,exist_ok=False)
    audit=dict(schema='flusim.transient.study.v1',archiveSha256=args.archive_hash,points=[],
               comparisons=[],gridScreenPassed=False,databaseReleased=False,
               status='preparing' if args.prepare else 'running')
    path=args.out/'study13.json'
    sweep.save(path,audit)
    last=None
    count=0
    def run_grid(grid,finer_time=False):
        label=grid+('-dt2' if finer_time else '')
        current={}
        for name,row in poses.items():
            case=args.out/label/name
            entry={'grid':label,'pose':name,'condition':row,'status':'preparing'}
            audit['points'].append(entry)
            sweep.save(path,audit)
            meta=prepare(case,inputs,row,grid,args,finer_time)
            entry.update(status='prepared',time=meta['timing'],layers=meta['mesh']['wallPlan13']['requestedLayers'])
            print(f"{label}/{name}: {entry['time']['minimumSteps']} steps or more, {entry['time']['end']:.5g} s")
            if not args.prepare:
                require(shutil.disk_usage(case).free>=2*1024**3,'Under 2 GiB free before solve')
                entry['status']='running'
                sweep.save(path,audit)
                current[name]=solve(case,meta,args.timeout)
                entry['status']='screened' if current[name]['screenPassed'] else 'rejected'
            sweep.save(path,audit)
        return current
    try:
        for grid in plan:
            current=run_grid(grid)
            if args.prepare:continue
            if last:
                check=compare(last,current)
                count=count+1 if check['passed'] else 0
                audit['comparisons'].append(dict(check,coarse=last['selected']['grid'],fine=grid))
                audit['gridScreenPassed']=count>=2
                sweep.save(path,audit)
            last=current
            if count>=2:break
        if args.time_check and (args.prepare or not args.refine or count>=2):
            short=run_grid(grid,True)
            if not args.prepare:
                audit['timeComparison']=compare(last,short,temporal=True)
                audit['timeScreenPassed']=audit['timeComparison']['passed']
        audit['status']='prepared' if args.prepare else ('screened' if
            all(r['screenPassed'] for r in last.values()) and (not args.refine or count>=2)
            and (not args.time_check or audit.get('timeScreenPassed')) else 'inconclusive')
    except Exception as e:
        audit.update(status='failed',reason=str(e))
        if audit['points'] and audit['points'][-1]['status'] in ('preparing','running'):
            audit['points'][-1]['status']='failed'
        raise
    finally:
        sweep.save(path,audit)
    print(audit['status'],path)
    return audit

def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('--out',required=True,type=Path,help='Fresh output directory')
    p.add_argument('--prepare',action='store_true',help='Write and inspect inputs without executing solver code')
    p.add_argument('--row',type=int,default=1,help='Powered condition, one-based')
    p.add_argument('--grid',choices=gs.ORDER,default='pilot')
    p.add_argument('--refine',action='store_true',help='Seek two consecutive passing grid checks')
    p.add_argument('--time-check',action='store_true',help='Repeat last successful grid with halved step and Courant limits')
    p.add_argument('--single',action='store_true',help='Skip automatic matched trim for one grid')
    p.add_argument('--gap-cells',type=int,choices=range(3,9),default=4)
    p.add_argument('--wall',choices=('resolved','log'),default='resolved')
    p.add_argument('--blades',type=int,default=3)
    p.add_argument('--direction',choices=(-1,1),type=int,default=1)
    p.add_argument('--kq',type=float,help='Measured single-condition Kq. Required unless supplied in sweep.')
    p.add_argument('--turns',type=int,default=8)
    p.add_argument('--warmup',type=int,help='Override discarded rotations. Short windows only produce diagnostics')
    p.add_argument('--steps-per-pass',type=int,default=32)
    p.add_argument('--timeout',type=int,default=86400)
    return p

if __name__=='__main__':
    try:
        result=execute(parser().parse_args())
        if result['status']=='inconclusive':sys.exit(2)
    except (OSError,ValueError,subprocess.TimeoutExpired,zipfile.BadZipFile) as exc:
        sys.exit('Transient study stopped. '+str(exc))
