from component29 import assess,build as previous,conforming20
import junction30,section30,sys,json
from pathlib import Path
def build(case,k,n):
    if k not in ('junction','part_elevator'):return previous(case,k,n)
    joint=k=='junction'
    options=[(.75,7,3,1.)] if n==6 else [
        (.70,9,4,1.,.25,.88),(.75,9,5,1.,-.28,.89),
        (.82,8,5,1.,.4,.92),(.66,10,5,1.15,.86,.88),
        (.81,10,6,1.,-.4,.92),(.78,9,6,.9,.1,.86)]
    if not joint:
        options=[(n,3,h,k,t,b,True) for h,t,b in [(.4,1.31,0.),(.42,1.38,.18),(.28,1.27,.22),(.38,1.42,.35),(.32,1.3,.1)]]
    records=[];best=float('inf');saved=None
    for opt in options:
        try:
            (junction30.trial if joint else section30.generate_trial)(case,*((n,)+opt if joint else opt))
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
