"""Conservative GCI estimate for a scalar over three independently qualified resolutions."""
import math,json,sys
from pathlib import Path
def gci(h,f):
    if not (len(h)==len(f)==3 and h[0]>h[1]>h[2]>0 and all(math.isfinite(v) for v in h+f)):
        return dict(available=False,reason='Invalid resolution/order')
    a,b=f[0]-f[1],f[1]-f[2]
    if not a*b>0 or abs(f[2])<1e-12:return dict(available=False,reason='Oscillatory or near-zero result; additional refinement required')
    target=a/b
    def ratio(p):return (h[0]**p-h[1]**p)/(h[1]**p-h[2]**p)
    lo,hi=.05,8.
    if not ratio(lo)<=target<=ratio(hi):return dict(available=False,reason='No defensible positive apparent order in range')
    for _ in range(80):
        mid=(lo+hi)/2
        if ratio(mid)<target:lo=mid
        else:hi=mid
    p=(lo+hi)/2;r=h[1]/h[2]
    err=abs(b/f[2]);return dict(available=True,apparentOrder=p,fineGCI=1.25*err/(r**p-1),fineRelativeChange=err)
def review(root):
    result={}
    for name in ('tow-10','tow-15','tow-20','oblique-trim','oblique-controls'):
        rows={}
        for path in root.rglob('point.json'):
            q=json.loads(path.read_text())
            if q.get('flow')==name and q.get('meshFamily')=='hybrid20' and q.get('passed') is True and q.get('mesh',{}).get('layerPassed') is True and q.get('wall',{}).get('passed') is True and q.get('point',{}).get('quality',{}).get('converged') is True:
                if q['grid'] in rows:raise ValueError('Duplicate qualified grid')
                rows[q['grid']]=q
        if set(rows)!={'standard','fine','finer'}:
            result[name]=dict(available=False,reason='Three qualified grids required');continue
        q=[rows[g] for g in ('standard','fine','finer')]
        h=[x['cells']**(-1/3) for x in q]
        result[name]={'drag':gci(h,[-x['point']['forceN'][0] for x in q]),
                      'momentMagnitude':gci(h,[math.hypot(*x['point']['momentNm']) for x in q]),
                      'note':'Global cell-count representative spacing; nonuniform hybrid grid GCI is a screening estimate.'}
    return dict(spatial=result,temporal=dict(available=False,reason='Requires three matched qualified transient runs; steady CFD has no physical time-step convergence.'))
if __name__=='__main__':
    Path(sys.argv[2]).write_text(json.dumps(review(Path(sys.argv[1])),indent=2,allow_nan=False))
