"""All published traces must cover the exact run interval and reconcile every cell."""
from pathlib import Path
import json,math,re,numpy as np
import audit30
def series(path,steps):
    a=np.asarray([[float(x) for x in line.replace('(',' ').replace(')',' ').split()] for line in path.read_text().splitlines() if line.strip() and not line.lstrip().startswith('#')])
    if a.ndim!=2 or len(a)!=steps or a.shape[1]<10 or not np.isfinite(a).all():raise ValueError('Incomplete/nonfinite loads')
    if not np.allclose(a[:,0],np.arange(1,steps+1)*.0001,rtol=0,atol=1e-10):raise ValueError('Unexpected times')
    if not np.allclose(a[:,1:4],a[:,4:7]+a[:,7:10],atol=1e-7,rtol=1e-5):raise ValueError('Unreconciled load components')
    b=a[steps//2:,1:4]
    jump=np.linalg.norm(np.diff(b,axis=0),axis=1)
    return dict(final=b[-1].tolist(),peakJump=float(jump.max()),relativePeakJump=float(jump.max()/max(np.linalg.norm(b,axis=1).max(),1e-10)))
def audit(root):
    try:audit30.audit(root)
    except SystemExit:pass
    q=json.loads((root/'audit30.json').read_text());steps=q['steps']
    folder=root/'postProcessing/loads/0'
    q['traces']={}
    for kind in ['force','moment']:
        q['traces'][kind]=series(folder/(kind+'.dat'),steps)
    valid=all(t['relativePeakJump']<.5 for t in q['traces'].values())
    count=len(re.findall('(?m)^Time = ',(root/'log.solve').read_text()))
    q['extendedPassed']=bool(count==steps and steps>=32 and valid and q['smokePassed'] and len(q['globalContinuity'])>=steps and len(q['calculated'])>=steps and not any(q['unaccountedCells']))
    q['performanceQualified']=False
    (root/'audit31.json').write_text(json.dumps(q,indent=2,allow_nan=False))
    print(q['surface'],q['traces'],q['extendedPassed'])
    if not q['extendedPassed']:raise SystemExit('Extended startup failed')
if __name__=='__main__':audit(Path('fin30'))
