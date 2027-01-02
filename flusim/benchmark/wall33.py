"""Matched SST plane-channel controls. No inference about separated vehicle flows."""
from pathlib import Path
import json,sys,math,os,hashlib
import numpy as np
import channel25,wall25
from gate32 import require
ITER=9000
cases=[('resolved',.5),('spalding',10),('spalding',30),('spalding',50),('log',30),('log',50)]

def prepare(case,ref,mode,target):
    require((mode,target) in cases,'Unknown wall model')
    os.environ['MESH27_CHANNEL_REFINE']='1'
    channel25.prepare(case,ref,target,'spalding' if mode=='resolved' else mode,period=.064)
    f=case/'system/controlDict'
    f.write_text(f.read_text()+'''
functions
{
    measured
    {
        type yPlus;
        libs ("libfieldFunctionObjects.so");
        executeControl timeStep;
        executeInterval 1500;
        writeControl timeStep;
        writeInterval 1500;
        log true;
    }
}
''')
    f.write_text(f.read_text().replace('1500;',str(ITER)+';'))
    if mode=='resolved':
        k=case/'0/k'
        k.write_text(k.read_text().replace('type kqRWallFunction; value uniform .001;', 'type fixedValue; value uniform 0;'))
        f=case/'0/nut'
        f.write_text(f.read_text().replace('nutUSpaldingWallFunction','nutLowReWallFunction'))
    f=case/'channel25.json'
    q=json.loads(f.read_text());q.update(mode=mode,iterations=ITER,finalCorrectorHistory=True,source=wall25.screen(ref),wallResolved=(mode=='resolved'))
    f.write_text(json.dumps(q,indent=2,allow_nan=False))

def vectors(f):
    import re
    body=f.read_text().split('internalField',1)[1].split(';',1)[0]
    return np.asarray([list(map(float,v.split())) for v in re.findall(r'\(([^()]+)\)',body) if len(v.split())==3])

def measure(case):
    try:channel25.report(case)
    except AssertionError:
        if 'passed' not in json.loads((case/'channel25.json').read_text()):raise
    q=json.loads((case/'channel25.json').read_text())
    path=next((case/'postProcessing/measured').rglob('yPlus.dat'))
    data=[line.split() for line in path.read_text().splitlines() if line.strip() and not line.startswith('#')]
    last=next(r for r in reversed(data) if float(r[0])==ITER and r[1]=='walls')
    yp=list(map(float,last[2:5]))
    require(len(yp)==3 and all(np.isfinite(v) and v>0 for v in yp),'No measured y+')
    latest=case/str(q['iterations']);C=vectors(latest/'C');U=vectors(latest/'U')
    require(len(C)==len(U)==q['expectedCells'],'Incomplete channel')
    y=np.minimum(C[:,1],2-C[:,1])
    centres=np.unique(y.round(10))
    profile=[float(U[np.isclose(y,k,atol=1e-9),0].mean()) for k in centres]
    actual=float(y.min()*q['solvedUTau']/q['nu'])
    q.update(nativeYPlus=yp,measuredYPlus=actual,positions=centres.tolist(),velocity=profile)
    refOK=abs(q['source']['ReTau']/int(os.environ['RETAU'])-1)<.08
    close=abs(yp[-1]/q['targetYPlus']-1)<.15 and abs(actual/q['targetYPlus']-1)<.15
    q['passed']=bool(q['passed'] and refOK and close and 'Mesh OK.' in (case/'log.checkMesh').read_text())
    (case/'wall33.json').write_text(json.dumps(q,indent=2,allow_nan=False))
    print('WALL33',q['mode'],q['targetYPlus'],yp,q['frictionError'],q['velocityProfileNRMSE'],q['pressureGradientDrift'],q['passed'])

def compare(folder,out):
    rows=[json.loads(p.read_text()) for p in sorted(folder.rglob('wall33.json'))]
    require(len(rows)==len(cases) and {(r['mode'],r['targetYPlus']) for r in rows}==set(cases),'Missing channel trials')
    base=next(r for r in rows if r['wallResolved'])
    require(len({r['source']['sha256'] for r in rows})==1,'Reference mismatch')
    ok=[]
    for r in rows:
        truth=np.interp(r['positions'],base['positions'],base['velocity'])
        r['relativeShearVsResolved']=abs((r['solvedUTau']/base['solvedUTau'])**2-1)
        r['velocityVsResolved']=float(np.sqrt(np.mean(((r['velocity']-truth)/base['bulkDNS'])**2)))
        if (base['passed'] and r['passed'] and not r['wallResolved'] and
            r['relativeShearVsResolved']<=.05 and r['velocityVsResolved']<=.05):
            ok.append([r['mode'],r['targetYPlus']])
    report=dict(cases=rows,eligible=ok,referencePassed=base['passed'],vehicleQualified=False,
                scope='Channel DNS and wall-resolved SST comparison only')
    out.write_text(json.dumps(report,indent=2,allow_nan=False))
    print('WALL33 eligible',ok)
    require(ok,'No paired wall-model candidate meets the channel criteria')
if __name__=='__main__':
    action=sys.argv[1]
    if action=='prepare':prepare(Path('sweepCase'),Path('dns.dat'),sys.argv[2],float(sys.argv[3]))
    elif action=='measure':measure(Path('sweepCase'))
    elif action=='compare':compare(Path('channels33'),Path('wall-pairs33.json'))
    else:raise ValueError(action)

