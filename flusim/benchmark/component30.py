from component29 import assess,build as previous,conforming20
import junction30,shell30,sys,json
from pathlib import Path
def build(case,k,n):
    if k not in ('junction','part_elevator'):return previous(case,k,n)
    joint=k=='junction'
    options=[(.75,7,3,1.),(.66,7,3,1.),(.74,8,3,.85),(.62,8,4,1.),(.72,7,2,1.)] if joint else [(n,3,h,k,t,1.,True) for h,t in [(.38,1.16),(.22,1.28),(.14,1.12),(.09,1.21),(.28,.94)]]
    records=[];best=float('inf');saved=None
    for opt in options:
        try:
            (junction30.trial if joint else shell30.generate_trial)(case,*((n,)+opt if joint else opt))
            q=json.loads((case/('junction30.json' if joint else 'shell30.json')).read_text())
            if joint:q=q['proxy']
            cost=max(q['angle']/63,.0012/max(q['det'],1e-20),.055/max(q['weight'],1e-20))
            records.append(dict(parameters=opt,metrics=q,cost=cost))
            if cost<best:
                best=cost
                saved={p:p.read_bytes() for p in [case/'alternative.msh',case/'condition.json',*case.glob('junction*.json'),*case.glob('shell*.json'),*case.glob('structured*.json'),*case.glob('elliptic*.json')]}
            if best<=1:break
        except ValueError as err:records.append(dict(parameters=opt,error=str(err)))
    (case/'recovery30.json').write_text(json.dumps(dict(trials=records,requiresNativeCheck=True),indent=2))
    if not saved:raise ValueError('No positive candidate')
    for path,data in saved.items():path.write_bytes(data)
if __name__=='__main__':
    mode,c,k,n=sys.argv[1:];c=Path(c)
    if mode=='build':build(c,k,int(n))
    elif mode=='patch':conforming20.patch(c)
    elif mode=='assess':assess(c,k,int(n))
    else:raise ValueError(mode)
