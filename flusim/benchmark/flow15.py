"""Steady 3D, public survey vehicle. Numerical reference, not experimental truth."""
import os,sys,json,hashlib,re
from pathlib import Path
import sweep,wall13,gap_refine,study13,transient13 as tr

CASE=Path('sweepCase')
STEPS=1600
FLOWS={}
for label,v in [('tow-10',1.),('tow-15',1.5),('tow-20',2.)]:
    FLOWS[label]=dict(speed=v,alphaDeg=0,betaDeg=0,rudderDeg=0,elevatorDeg=0,aileronDeg=0,rpm=0)
FLOWS['oblique-trim']=dict(FLOWS['tow-15'],alphaDeg=2,betaDeg=2,rpm=800)
FLOWS['oblique-controls']=dict(FLOWS['oblique-trim'],rudderDeg=4,elevatorDeg=3,aileronDeg=2)

def prepare(case,name,grid):
    row=FLOWS[name]
    archive=Path('multipart.zip')
    sha=hashlib.sha256(archive.read_bytes()).hexdigest()
    if sha!=study13.ARCHIVE:raise ValueError('Public benchmark geometry changed')
    job,study,blobs,geom=sweep.read_sweep(archive)
    case.mkdir()
    m=sweep.prepare(case,job,study,blobs,geom,row,grid,STEPS)
    if m['hinges']:gap_refine.apply(case,m,4)
    plan=wall13.apply(case,m,job,row,target_yplus=1.45,layers=10,growth=1.28)
    mesh=m['mesh']
    f=case/'system/snappyHexMeshDict'
    s=f.read_text()
    for a,b in [('nBufferCellsNoExtrude 1;','nBufferCellsNoExtrude 0;'),
                ('featureAngle 65;','featureAngle 120;'),
                ('nSmoothThickness 15;','nSmoothThickness 3;'),
                ('nSmoothNormals 5;','nSmoothNormals 8;'),
                ('maxFaceThicknessRatio 0.5;','maxFaceThicknessRatio 0.8;'),
                ('minDeterminant 0.001;','minDeterminant 1e-7;'),
                ('minFaceWeight 0.05;','minFaceWeight 0.005;'),
                ('minTetQuality 1e-15;','minTetQuality -1e30;'),
                ('minVolRatio 0.01;','minVolRatio 0.001;')]:
        s=tr.replace(s,a,b)
    for p,t in mesh['patchTargets'].items():
        if p=='hull':continue
        level=t['level'];new=level+1
        s=tr.replace(s,f'{p} {{ level ({level} {level});',f'{p} {{ level ({new} {new});')
        band=f'{p} {{ mode distance; levels ('
        s=tr.replace(s,band,band+'('+format(t['cell'],'.12g')+' '+str(new)+') ')
        t.update(level=new,cell=t['cell']/2)
        local=plan['patches'][p]
        local['localCellM']=min(local['localCellM'],t['cell'])
        if local['lastLayerM']>.85*local['localCellM']:raise ValueError('Prism stack exceeds local allowance')
    cap={'standard':3200000,'fine':5000000,'finer':5900000}[grid]
    for key in ('maxGlobalCells','maxLocalCells'):
        s=tr.replace(s,f'{key} {mesh["cellLimit"]};',f'{key} {cap};')
    mesh.update(cellLimit=cap,layerVariant='edge-fin',extraFinLevels=1)
    f.write_text(s)
    f=case/'system/fvSchemes'
    f.write_text(tr.replace(f.read_text(),'div(phi,U) bounded Gauss linearUpwind grad(U);','div(phi,U) bounded Gauss upwind;'))
    f=case/'system/controlDict'
    f.write_text(tr.replace(f.read_text(),'type yPlus;', 'type yPlus;\n        writeFields false;'))
    (case/'system/decomposeParDict').write_text('FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; } numberOfSubdomains 4; method scotch;\n')
    m.update(stage='steady',grid=grid,pose=name,divisor=1,condition=row,archiveSha256=sha,
             benchmark='public-survey-2027-01',steps=STEPS)
    sweep.save(case/'condition.json',m);sweep.save(case/'job.json',job)
    print('Prepared',name,grid,row,mesh['patchTargets'])

def report(case):
    m=json.loads((case/'condition.json').read_text())
    job=json.loads((case/'job.json').read_text())
    q=dict(schema='flusim.benchmark.steady.v1',flow=m['pose'],grid=m['grid'],condition=m['condition'],
           archiveSha256=m['archiveSha256'],experimentalValidation=False,passed=False,issues=[],
           numerics='steady k-omega SST, bounded upwind, fixed geometry and prescribed disk if powered')
    try:
        mesh=study13.mesh_read(case,m);q.update(mesh=mesh,cells=mesh['cells'])
        if not mesh['layerPassed']:q['issues'].append(mesh['layerFailure'])
        log=(case/'log.simpleFoam').read_text(errors='replace')
        q['steps']=len(re.findall(r'(?m)^Time = \d+\s*$',log))
        q['point']=sweep.analyse(case,job,m['condition'],m,mesh,log,STEPS,'2606')
        wall=wall13.audit(mesh,q['point']['quality']['yPlus'],strict=False);q['wall']=wall
        if not wall['passed']:q['issues'].append('Solved wall y+ failed')
        q['passed']=not q['issues']
    except Exception as exc:q['issues'].append(str(exc))
    finally:
        study13.save(case,q)
        print('FLOW15',q['flow'],q['grid'],q.get('cells'),q.get('steps'),q['passed'],q['issues'])
    return q

if __name__=='__main__':
    if sys.argv[1]=='make':prepare(CASE,os.environ['FLOW'],os.environ['GRID'])
    else:report(CASE)
