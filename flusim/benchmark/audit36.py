"""Recheck every original Adaptive35 gate plus the two native pressure projections."""
from pathlib import Path
import re,json,sys
import numpy as np
from gate32 import read,require
from case36 import speed_factor
from audit35 import review,columns,LIMITS
from io36 import crosscheck,constraint

def projections(log,m):
    rows=re.findall(r'(?m)^PROJECTION36 (.*)$',log)
    n=m['steps']
    data=np.array([list(map(float,row.split())) for row in rows])
    require(data.shape==(2*n,6) and np.isfinite(data).all(),'Missing or non-finite pressure projections')
    steps=np.repeat(np.arange(1,n+1),2); t=steps*m['dt']
    require(np.array_equal(data[:,0],steps) and np.allclose(data[:,1],t,atol=1.e-11,rtol=0),'Wrong pressure times')
    require(min(data[:,4])>0 and np.all(data[:,3:]>=0),'Missing pressure gradient measure')
    return dict(inletError=float(max(abs(data[:,2]+m['speed']*speed_factor(m,t)))),
                fluxIdentityError=float(max(data[:,5])),maxOperatorDifference=float(max(data[:,3]/data[:,4])),
                projections=len(rows))

def evaluate(root):
    result=review(root,extended=True,adaptive36=True)
    m=read(root/'case35.json')
    cfg=(root/'0/U').read_text()
    p=(root/'0/p').read_text()
    require('internalField uniform (0 0 0);' in cfg and cfg.count('uniformValue table')==2 and
            'internalField uniform 0;' in p,'Unverified initial state')
    require(('fluxCorrection true; zone 0;' in p)==m['correctFringe'],'Wrong pressure interface')
    d=result['projection36']=projections((root/'log.solve').read_text(),m)
    result['checks'].update(inlet=d['inletError']<1e-9,pressureFlux=d['fluxIdentityError']<1.e-12)
    if m['hullConstraint36']:
        log=(root/'log.solve').read_text()
        require('hullConstraint36 true;' in (root/'system/fvSolution').read_text(),'Missing integral constraint')
        fixed=result['fixed36']=crosscheck(log,m)
        response=result['constraint36']=constraint(log,m)
        result['checks'].update(fixedMomentum=fixed['peakFixedMomentum']<=LIMITS['momentum'],
            fixedMass=fixed['peakFixedMass']<=LIMITS['external'],constraint=response['afterOverCorrectedFlux']<1.e-9
            and response['transferDefect']<1.e-8 and response['harmonicResidual']<=2.e-11)
    a=columns(root/'live35.csv')
    # Normalised absolute local divergence detects opposing errors hidden
    # by signed net flux. Retain the original regional, global and wall gates.
    div=a['divL1']/a['throughput']
    result['peakDivThroughput']=float(max(div))
    result['checks']['absoluteContinuity']=bool(max(div)<=.005)
    result.update(passed=all(result['checks'].values()),rampSteps=m['ramp'],
                  completeStroke=m['mode']=='stroke36',solverQualified=False,release=False)
    return result

if __name__=='__main__':
    root=Path(sys.argv[1] if len(sys.argv)>1 else 'moving35')
    try:
        r=evaluate(root)
    except Exception as exc:
        if root.exists():(root/'audit36.json').write_text(json.dumps(dict(error=str(exc),passed=False,solverQualified=False,release=False)))
        raise
    (root/'audit36.json').write_text(json.dumps(r,indent=2,allow_nan=False))
    print('AUDIT36',r['kind'],r['mode'],r['passed'],'failed',[k for k,v in r['checks'].items() if not v])
    print('BUDGET36',{k:r['flow'][k]['peak'] for k in ('momentum','localMomentum','external','interface','wall')},
          r['componentCheck']['peakByRegion'],'divL1',r['peakDivThroughput'],'Co',r['flow']['maxCo'])
    print('PROFILES36',r['projection36'])
    require(r['passed'],'Adaptive36 rejected')
