"""CI adapter. Uses the original solver screens without modifying thresholds."""
from pathlib import Path
import base64, gzip, sys, os, json, re, hashlib, math, traceback
import sweep, transient13 as tr, time_history13 as hist, wall13, rotor13
from foamcase import require

CASE = Path('sweepCase')
ARCHIVE = '43516a664a2af4e7594b54be69b26536ca0200571d5d5240a98a07c7abb4e3fb'
LEVELS = ('pilot', 'standard', 'fine', 'finer')
POSES = ('straight', 'selected', 'trim')

def prepare(case, grid, pose, divisor, mode='full'):
    require(mode in ('trial','full','mesh'), 'Invalid stage')
    require(grid in LEVELS and pose in POSES and divisor in (1,2,4,8), 'Unrecognised case')
    a=tr.parser().parse_args(['multipart.zip','--out',str(case),'--kq','0.03'])
    a.archive_hash=hashlib.sha256(a.archive.read_bytes()).hexdigest()
    require(a.archive_hash==ARCHIVE, 'Assembly has changed')
    inputs=sweep.read_sweep(a.archive)
    conditions=tr.targets(inputs[1],1 if pose=='straight' else 2,True)
    variant=os.getenv("LAYER","stock")
    if mode=='mesh' and variant=='stock' and divisor!=1:
        variant={2:"buffer",4:"compact",8:"compact-flat"}[divisor]
        divisor=1
    opts={'stock':(14,1.2), 'buffer':(14,1.2),'compact':(9,1.23),'compact-flat':(8,1.28)}
    if variant=='prism':
        opts['prism']=((14,1.2) if divisor in (1,2) else (9,1.23))
    style=divisor if variant in ('prism','edge') and mode=='mesh' else int(os.getenv('STYLE','1'))
    if variant=='edge':
        opts['edge']=(10,1.28) if style in (1,2) else (14,1.2)
        if mode=='mesh':divisor=1
    if variant=='prism' and mode=='mesh':divisor=1
    count,growth=opts[variant]
    original=wall13.apply
    def adjust(*args,**kwargs):
        kwargs.update(layers=count,growth=growth)
        if variant=='edge' and style in (1,2):kwargs['target_yplus']=1.45
        return original(*args,**kwargs)
    wall13.apply=adjust
    try:
        m=tr.prepare(case,inputs,conditions['trim' if pose=='trim' else 'selected'],grid,a)
    finally:
        wall13.apply=original
    if variant!='stock':
        f=case/'system/snappyHexMeshDict'
        s=f.read_text().replace("nBufferCellsNoExtrude 1;", "nBufferCellsNoExtrude "+("-1" if variant=="compact-flat" else "0")+";")
        if variant.startswith('compact'):
            s=s.replace("featureAngle 65;","featureAngle 95;").replace("minFaceWeight 0.05;", "minFaceWeight 0.01;").replace("minVolRatio 0.01;","minVolRatio 0.001;")
        if variant in ('prism','edge'):
            s=s.replace('minDeterminant 0.001;', 'minDeterminant 1e-7;').replace('minFaceWeight 0.05;','minFaceWeight 0.005;')
            s=s.replace('minTetQuality 1e-15;','minTetQuality -1e30;')
            s=s.replace('minVolRatio 0.01;','minVolRatio 0.001;')
            if style in (2,8):s=s.replace('nBufferCellsNoExtrude 0;', 'nBufferCellsNoExtrude 1;')
            if variant=='edge':
                s=s.replace("featureAngle 65;", "featureAngle 120;").replace("nSmoothThickness 15;","nSmoothThickness 3;").replace("nSmoothNormals 5;","nSmoothNormals 8;")
                s=s.replace("maxFaceThicknessRatio 0.5;","maxFaceThicknessRatio 0.8;")
            m['mesh']['prismStyle']=style
        f.write_text(s)
    if os.getenv('FIN_LEVEL')=='1':
        require(variant=='edge' and grid in ('standard','fine','finer'), 'Select a qualified layer recipe and base grid')
        mesh=m['mesh']
        f=case/'system/snappyHexMeshDict'
        s=f.read_text()
        for name,target in mesh['patchTargets'].items():
            if name=='hull': continue
            level=target['level']
            new=level+1
            s=tr.replace(s,name+' { level ('+str(level)+' '+str(level)+');',name+' { level ('+str(new)+' '+str(new)+');')
            band=name+' { mode distance; levels ('
            s=tr.replace(s,band,band+'('+format(target['cell'],'.12g')+' '+str(new)+') ')
            target.update(level=new,cell=target['cell']/2)
            local=mesh['wallPlan13']['patches'][name]
            local['localCellM']=min(local['localCellM'],target['cell'])
            require(local['lastLayerM']<=.85*local['localCellM'],'Insufficient control clearance')
        cap={'standard':3200000,'fine':5000000,'finer':5900000}[grid]
        for key in ['maxLocalCells','maxGlobalCells']:
            s=tr.replace(s,key+' '+str(mesh['cellLimit'])+';',key+' '+str(cap)+';')
        mesh.update(cellLimit=cap,extraFinLevels=1)
        f.write_text(s)
        variant='edge-fin'
    m['mesh']['layerVariant']=variant
    cfg=m['timing']
    m.update(stage=mode,pose=pose,divisor=divisor)
    cfg['maxCo']/=divisor
    cfg['maxDeltaT']/=divisor
    cfg['stepsPerPass']*=divisor
    cfg['minimumSteps']=math.ceil(cfg['end']/cfg['maxDeltaT']-1e-7)
    ctrl=case/'system/controlDict'
    s=tr.replace(ctrl.read_text(),'type yPlus;', 'type yPlus;\n        writeFields false;')
    # Leave 1% margin for the adjustable writing clock to land exactly at endTime.
    for key, value in [('maxCo',cfg['maxCo']),('maxDeltaT',.99*cfg['maxDeltaT']),('deltaT',cfg['maxDeltaT']/100)]:
        s,n=re.subn('(?m)^'+key+r'\s+[^;]+;', key+' '+format(value,'.14g')+';',s)
        require(n==1,'Malformed time controls')
    if mode=='trial':
        s=re.sub('(?m)^endTime .*;', 'endTime 0.016;',s)
        s=re.sub('(?m)^writeInterval .*;', 'writeInterval 0.016;',s)
    ctrl.write_text(s)
    m['numerics']={'maxStepUsed':.99*cfg['maxDeltaT'],'outer':2,'pressure':2,'nonOrthogonal':1,
                    'scheme':'backward, linearUpwind grad(U)'}
    if os.getenv('WALL_CLOSURE','resolved')=='spalding':
        f=case/'0/nut'
        f.write_text(f.read_text().replace('type nutLowReWallFunction;', 'type nutUSpaldingWallFunction; maxIter 100; tolerance 1e-7;'))
        f=case/'0/k'
        f.write_text(f.read_text().replace('type kLowReWallFunction;', 'type kqRWallFunction;'))
        m['numerics']['wallClosure']='Spalding diagnostic'
    if os.getenv('PISO','0')=='1':
        f=case/'system/fvSolution'
        f.write_text(f.read_text().replace("nOuterCorrectors 2;", "nOuterCorrectors 1;")
                     .replace("nNonOrthogonalCorrectors 1;", "nNonOrthogonalCorrectors 0;")
                     .replace("tolerance 1e-8;", "tolerance 1e-6;")
                     .replace("tolerance 1e-9;", "tolerance 1e-7;"))
        m['numerics'].update(outer=1,nonOrthogonal=0,pTolerance=1e-6,fieldTolerance=1e-7)
    sweep.save(case/'condition.json',m)
    print('INPUT',grid,pose,mode,m['condition'],cfg)
    return m

def save(case, out):
    data=json.dumps(out,allow_nan=False,sort_keys=True,indent=2)
    (case/'point.json').write_text(data+'\n')
    encoded=base64.b64encode(gzip.compress(data.encode(),mtime=0)).decode()
    for i in range(0,len(encoded),1400):
        print('POINT13:'+encoded[i:i+1400])
    print('POINT_DIGEST',hashlib.sha256(data.encode()).hexdigest())

def mesh_read(case,m):
    path=case/'constant/polyMesh'
    surface=(case/'log.surfaceCheck').read_text()
    require('Surface is closed' in surface and 'Surface is not self-intersecting' in surface,'Invalid surface')
    mesh=sweep.mesh_quality((case/'log.checkMesh').read_text(),(path/'boundary').read_text(),m)
    h=hashlib.sha256()
    for name in ('points','faces','owner','neighbour','boundary'):
        with (path/name).open('rb') as f:
            for chunk in iter(lambda:f.read(1048576),b''):h.update(chunk)
    mesh['meshSha256']=h.hexdigest()
    if m.get('meshFamily')=='hybrid20':
        import conforming20
        q=json.loads((case/'hybrid20.json').read_text())
        require(q.get('strictTopologyPassed') is True and q.get('mode')=='hybrid','Unqualified hybrid mesh')
        require(q['meshSha256']==mesh['meshSha256']==conforming20.mesh_digest(case),'Imported hybrid mesh changed')
        require(q['prisms']+q['tetrahedra']==mesh['cells'],'Hybrid cell count changed')
        require(mesh['maxNonOrtho']<=65 and mesh['maxSkew']<=4,'Hybrid metrics exceed gate')
        rows={}
        for name,w in q['walls'].items():
            require(mesh['patchFaces'][name]==w['faces'] and w['layers']>=10,'Hybrid wall coverage mismatch')
            rows[name]=dict(reportedFaces=w['faces'],targetLayers=w['layers'],meanLayers=w['layers'],
                            meanThicknessM=w['projectedMeanStackM'],thicknessPercent=100*w['projectedMeanStackM']/w['stackM'])
        wall13._layers(mesh,rows)
        require(q['prisms']==sum(w['faces']*w['layers'] for w in q['walls'].values()),'Prism count mismatch')
        mesh.update(patchLayers=rows,lastLayerRows=rows,layerPassed=True)
        sweep.save(case/'mesh.json',mesh)
        return mesh
    snappy=(case/'log.snappyHexMesh').read_text()
    mesh['lastLayerRows']={}
    for line in snappy.splitlines():
        parts=line.split()
        if len(parts)==6 and parts[0] in m['patches'] and parts[1].isdigit() and parts[2].isdigit():
            mesh['lastLayerRows'][parts[0]]=list(map(float,parts[1:]))
    mesh['layerPassed']=False
    try:
        wall13.check_attainment(snappy,mesh)
        mesh['layerPassed']=True
    except Exception as e:
        mesh['layerFailure']=str(e)
    sweep.save(case/'mesh.json',mesh)
    return mesh

def report(case):
    m=json.loads((case/'condition.json').read_text())
    out={k:m[k] for k in ('stage','grid','condition','pose','divisor','numerics','archiveSha256','timing')}
    out.update(databaseReleased=False,screenPassed=False,issues=[],complete=False,
               commit=os.getenv('GITHUB_SHA'),runId=os.getenv('GITHUB_RUN_ID'))
    out['rotor']=m['rotor13']
    try:
        mesh=mesh_read(case,m)
        out.update(meshSha256=mesh['meshSha256'],cells=mesh['cells'],mesh=mesh)
        if not mesh['layerPassed']:out['issues'].append(mesh['layerFailure'])
        if m['stage']=='mesh':return
        log=(case/'log.pimpleFoam').read_text(errors='replace')
        times=[float(v) for v in re.findall(r'(?m)^Time\s*=\s*(\S+)\s*$',log)]
        status=dict(steps=len(times),endTime=times[-1] if times else 0,
                    endMarker=bool(re.search(r'(?m)^End\s*$',log)))
        out['actual']=status
        if times:
            status['peakDt']=max(b-a for a,b in zip([0.]+times,times))
            elapsed=re.findall(r'ClockTime = ([\d.]+) s',log)
            if elapsed:status['wallSeconds']=float(elapsed[-1])
        out['sourceAudit']=rotor13.audit(log,m['rotor13'])
        if m['stage']=='trial':
            out['issues'].append('Commissioning interval only')
            require(status['endMarker'] and hist.close(status['endTime'],.016),'Failed pilot')
            return
        cfg=m['timing']
        require(times and hist.close(times[-1],cfg['end']) and status['endMarker'],
                'Incomplete time integration')
        # Keep descriptive means from a complete clock even if quality gates reject the point.
        win=hist.Window(times,cfg)
        back=sweep.transpose(m['bodyToWind'])
        out['diagnosticLoads']={}
        for k,d in [('total','hullForces'),*m['loadMonitors'].items()]:
            entry,_=hist.loads(case/'postProcessing'/d,times,win,back,m['hinges'].get(k))
            out['diagnosticLoads'][k]=entry
        out['complete']=True
        if not mesh['layerPassed'] or 'wallClosure' in m['numerics']:
            out['issues'].append('Descriptive means only. Unqualified wall treatment.')
            try:
                _,out['quality']=hist.solver_clock(log,cfg)
            except ValueError as err:out['issues'].append(str(err))
            raw=hist.records(hist.run.monitor(case/'postProcessing/wake','U'),3*len(m['wakePositions']),times,win.first)
            out['diagnosticWakeBody']=[sweep.transform(back,[win.mean([r[i+j] for r in raw]) for j in range(3)]) for i in range(0,len(raw[0]),3)]
            wall=hist.run.monitor(case/'postProcessing/wall','yPlus.dat')
            measured={p:[] for p in m['patches']}
            for line in wall.read_text().splitlines():
                parts=line.split('#')[0].split()
                if len(parts)==5 and float(parts[0])>=cfg['start']:
                    measured[parts[1]].append(list(map(float,parts[2:])))
            out['actualYPlus']={p:dict(meanMin=min(x[2] for x in series),meanMax=max(x[2] for x in series),peak=max(x[1] for x in series)) for p,series in measured.items() if series}
            return
        point=hist.reduce_case(case,m,mesh,log)
        out.update(point)
        out.pop('diagnosticLoads')
    except Exception as e:
        out['issues'].append(str(e))
        out['screenPassed']=False
        raise
    finally:
        print('OBSERVED',out.get('cells'),out.get('actual'),out['issues'])
        save(case,out)

if __name__=='__main__':
    if sys.argv[1]=='make':
        prepare(CASE, os.getenv('GRID','pilot'),os.getenv('POSE','selected'),
                int(os.getenv('DIVISOR','1')),os.getenv('STAGE','trial'))
    elif sys.argv[1]=='report':
        report(CASE)
    else:
        raise SystemExit('Choose make or report')
