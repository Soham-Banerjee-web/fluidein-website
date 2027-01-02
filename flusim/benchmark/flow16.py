"""Public fixed-body benchmark recovery; strict mesh/solver gates and restarts."""
import hashlib,json,math,os,re,shutil,sys,tarfile
from pathlib import Path
import flow15,study13,sweep,wall13,gap_refine,transient13 as tr
import segment13 as seg
CASE=Path('sweepCase')
# Numerical verification uses the same governing equations, geometry and
# flow rows. Separate wall spacing, hull and appendage refinement.
STEPS=1600
CAP={'standard':4800000,'fine':6500000,'finer':8000000}
PROFILES={'balanced':(.45,18,1.20,1,2),'balanced-alt':(.6,16,1.22,1,2)}
def prepare(case,flow,grid,profile):
    row=flow15.FLOWS[flow]
    archive=Path('multipart.zip')
    sha=hashlib.sha256(archive.read_bytes()).hexdigest()
    if sha!=study13.ARCHIVE:raise ValueError('Benchmark geometry changed')
    job,study,blobs,geom=sweep.read_sweep(archive)
    case.mkdir()
    m=sweep.prepare(case,job,study,blobs,geom,row,grid,STEPS)
    if m['hinges']:gap_refine.apply(case,m,4)
    target,n,growth,hull_levels,fin_levels=PROFILES[profile]
    mesh=m['mesh']
    # Preserve independent offsets across all three global resolutions.
    f=case/'system/snappyHexMeshDict'
    s=f.read_text()
    for patch,t in mesh['patchTargets'].items():
        offset=hull_levels if patch=='hull' else fin_levels
        old=t['level'];new=old+offset;h=t['cell']/2**offset
        s=tr.replace(s,f'{patch} {{ level ({old} {old});',f'{patch} {{ level ({new} {new});')
        band=f'{patch} {{ mode distance; levels ('
        s=tr.replace(s,band,band+'('+format(2.0*h,'.12g')+' '+str(new)+') ')
        t.update(level=new,cell=h)
    mesh['surfaceLevel']=mesh['patchTargets']['hull']['level']
    mesh['targetSurfaceCell']=mesh['patchTargets']['hull']['cell']
    for k in ('maxGlobalCells','maxLocalCells'):
        s=tr.replace(s,f'{k} {mesh["cellLimit"]};',f'{k} {CAP[grid]};')
    mesh['cellLimit']=CAP[grid]
    f.write_text(s)
    # The first-cell estimate is taken at the actual flow speed; achieved
    # wall y+ and layer coverage, not the estimate, decide acceptance.
    plan=wall13.apply(case,m,job,row,target_yplus=target,layers=n,growth=growth)
    s=f.read_text()
    for a,b in [('nBufferCellsNoExtrude 1;','nBufferCellsNoExtrude 0;'),
                ('featureAngle 65;','featureAngle 120;'),
                ('nSmoothThickness 15;','nSmoothThickness 3;'),
                ('nSmoothNormals 5;','nSmoothNormals 8;'),
                ('maxFaceThicknessRatio 0.5;','maxFaceThicknessRatio 0.8;'),
                ('nRelaxIter 8;','nRelaxIter 12;'),
                ('nLayerIter 80;','nLayerIter 120;'),
                ('minDeterminant 0.001;','minDeterminant 1e-7;'),
                ('minFaceWeight 0.05;','minFaceWeight 0.005;'),
                ('minTetQuality 1e-15;','minTetQuality -1e30;'),
                ('minVolRatio 0.01;','minVolRatio 0.001;')]:s=tr.replace(s,a,b)
    f.write_text(s)
    mesh.update(layerVariant='balanced16',retryProfile=profile,hullExtraLevels=hull_levels,finExtraLevels=fin_levels)
    f=case/'system/fvSchemes'
    f.write_text(tr.replace(f.read_text(),'div(phi,U) bounded Gauss linearUpwind grad(U);','div(phi,U) bounded Gauss upwind;'))
    pressure(case,steady=True)
    f=case/'system/controlDict'
    s=tr.replace(f.read_text(),'type yPlus;', 'type yPlus;\n        writeFields false;')
    for k,v in {'startFrom':'latestTime','writeInterval':100,'writeFormat':'binary','writePrecision':17,'timePrecision':17}.items():
        s,n=re.subn(r'(?m)^'+k+r'\s+[^;]+;',f'{k} {v};',s)
        if n!=1:raise ValueError('Missing '+k)
    # All wall observations are retained; restart endpoints need not be
    # multiples of 100. The abort object provides a clean write on wall time.
    s=s.replace(f'executeInterval {STEPS};','executeInterval 1;').replace(f'writeInterval {STEPS};','writeInterval 1;')
    s,n=re.subn(r'(?m)^functions\s*\{',lambda x:x[0]+seg.ABORT.replace('STOP13','STOP16'),s)
    if n!=1:raise ValueError('Missing monitors')
    s=s.replace('writeCompression off;', 'writeCompression off;\npurgeWrite 1;')
    f.write_text(s)
    (case/'system/decomposeParDict').write_text('FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; } numberOfSubdomains 4; method scotch;\n')
    m.update(stage='steady',grid=grid,pose=flow,divisor=1,condition=row,archiveSha256=sha,
             benchmark='public-survey-2027-01',steps=STEPS,retryProfile=profile,meshFamily='balanced16',
             numerics='potential initialization; steady SST bounded upwind; GAMG unscaled correction')
    sweep.save(case/'condition.json',m);sweep.save(case/'job.json',job)
    print('FLOW16 PREPARED',flow,grid,profile,mesh['patchTargets'],plan['patches'])

def pressure(case,steady):
    f=case/'system/fvSolution';s=f.read_text()
    s=tr.replace(s,'smoother GaussSeidel;', 'smoother GaussSeidel;\n        scaleCorrection no;\n        nPostSweeps 2;\n        nCellsInCoarsestLevel 40;\n        maxIter 200;')
    # potentialFoam uses a scalar potential, not the pressure field.
    s=tr.replace(s,'solvers\n{','solvers\n{\n    Phi { solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; maxIter 1000; }')
    s+='\npotentialFlow { nNonOrthogonalCorrectors 3; }\n'
    if steady:
        for a,b in [('consistent yes;','consistent no;'),('p 0.3;','p 0.15;'),
                    ('U 0.7; k 0.6; omega 0.6;','U 0.35; k 0.3; omega 0.3;')]:s=tr.replace(s,a,b)
    f.write_text(s)

def mesh_gate(case):
    m=seg.read(case/'condition.json');mesh=study13.mesh_read(case,m)
    print('FLOW16 MESH',mesh['cells'],mesh['layerPassed'],mesh.get('layerFailure'),mesh['lastLayerRows'])
    if not mesh['layerPassed']:raise ValueError(mesh['layerFailure'])

STATE='steady16.json'
HIST='steady16-history'
def last_dirs(case,index):
    paths=[]
    for rank in seg.ranks(case):
        dirs=[p for p in rank.iterdir() if p.is_dir() and p.name.isdigit()]
        seg.need(bool(dirs),'No steady checkpoint')
        d=max(dirs,key=lambda p:int(p.name))
        seg.need(int(d.name)==index,'Rank checkpoint time mismatch')
        for name in ('p','U','k','omega','nut','phi'):
            seg.need((d/name).is_file() and (d/name).stat().st_size>0,'Missing field '+str(d/name))
        paths.extend([rank/'constant',d])
    return paths
def payload(case,index):
    dirs=[case/x for x in ('0','system','constant',HIST)]+last_dirs(case,index)
    return [p for d in dirs for p in seg.files(d)]+[case/'condition.json',case/'job.json',case/'mesh.json',*case.glob('hybrid20.json'),*case.glob('log.*')]
def begin(case):
    if (case/STATE).exists():
        state=seg.read(case/STATE)
        seg.need(not state['complete'],'Already complete')
        seg.need(seg.digest(payload(case,state['end']),case)==state['sha256'],'Checkpoint changed')
    seg.need(not (case/'log.simpleFoam').exists() and not (case/'postProcessing').exists(),'Unsealed solver output')
    (case/'STOP16').unlink(missing_ok=True)
def records(log):
    s=log.read_text(errors='replace')
    seg.need(re.search(r'(?m)^\s*End\s*$',s) and not re.search(r'FOAM FATAL|floating point exception(?! trapping enabled \(FOAM_SIGFPE\)\.)|\b(?:nan|inf)\b',s,re.I),'Incomplete/nonfinite SIMPLE segment')
    return [int(n) for n in re.findall(r'(?m)^Time\s*=\s*(\d+)\s*$',s)]
def monitors(case,m,first,last):
    post=case/'postProcessing'
    names= [(n,f,9) for n in ['hullForces',*m['loadMonitors'].values()] for f in ('force.dat','moment.dat')]
    n=len(m['wakePositions'])
    names += [('wake','U',3*n),('wake','k',n),('wake','omega',n),('wall','yPlus.dat',0)]
    for name,f,width in names:
        paths=list((post/name).glob('*/'+f))
        seg.need(len(paths)==1,'Missing or ambiguous monitor '+name+'/'+f)
        p=paths[0];expected=first;patches=set()
        for line in p.read_text().splitlines():
            line=line.partition('#')[0].strip()
            if not line:continue
            row=line.replace('(',' ').replace(')',' ').split()
            seg.need(float(row[0])==expected,'Monitor time gap/overlap '+str(p))
            values=row[1:] if width else row[2:]
            seg.need(len(values)==(width or 3) and all(math.isfinite(float(x)) and abs(float(x))<1e20 for x in values),'Invalid monitor '+str(p))
            if not width:
                seg.need(row[1] in m['patches'] and row[1] not in patches,'Duplicate/invalid wall patch')
                patches.add(row[1])
                if len(patches)<len(m['patches']):continue
                patches.clear()
            expected+=1
        seg.need(expected==last+1 and not patches,'Incomplete monitor '+str(p))
        yield p,Path('postProcessing')/name/'0'/f
def seal(case,archive):
    m=seg.read(case/'condition.json')
    state=seg.read(case/STATE) if (case/STATE).exists() else dict(end=0,segments=[])
    t=records(case/'log.simpleFoam')
    seg.need(t and t==list(range(state['end']+1,t[-1]+1)) and t[-1]<=m['steps'],'Incomplete iteration sequence')
    list(monitors(case,m,t[0],t[-1]))
    done=t[-1]==m['steps']
    if not done:last_dirs(case,t[-1])
    d=case/HIST/str(len(state['segments'])+1);d.mkdir(parents=True)
    for n in ('log.simpleFoam','postProcessing'):(case/n).rename(d/n)
    (case/'STOP16').unlink(missing_ok=True)
    state['segments'].append([t[0],t[-1]])
    state.update(end=t[-1],complete=done)
    if done:
        state.pop('sha256',None)
        for i,(a,b) in enumerate(state['segments'],1):
            folder=case/HIST/str(i)
            seg.need(records(folder/'log.simpleFoam')==list(range(a,b+1)),'History changed')
            for p,rel in [(folder/'log.simpleFoam',Path('log.simpleFoam')),*monitors(folder,m,a,b)]:
                out=case/rel;out.parent.mkdir(parents=True,exist_ok=True)
                with out.open('xb' if i==1 else 'ab') as dest,p.open('rb') as src:
                    shutil.copyfileobj(src,dest);dest.write(b'\n')
    else:
        paths=payload(case,t[-1]);state['sha256']=seg.digest(paths,case)
    seg.atomic(case/STATE,json.dumps(state,indent=2)+'\n')
    if not done:
        with tarfile.open(archive,'x') as tar:
            for p in [case/STATE,*paths]:tar.add(p,arcname=str(Path(case.name)/p.relative_to(case)),recursive=False)
    print('FLOW16 CHECKPOINT',state)
    return state
def report(case):
    q=flow15.report(case)
    if not q['passed']:raise SystemExit(2)
if __name__=='__main__':
    action=sys.argv[1]
    if action=='make':prepare(CASE,os.environ['FLOW'],os.environ['GRID'],os.environ['PROFILE'])
    elif action=='mesh-gate':mesh_gate(CASE)
    elif action=='begin':begin(CASE)
    elif action=='seal':seal(CASE,Path('next.tar'))
    elif action=='report':report(CASE)
    else:raise ValueError(action)
