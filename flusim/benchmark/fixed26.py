import sys,json
from pathlib import Path
import flat25
# Same wall footprint, stack, and bend at every resolution. 
p=Path(sys.argv[1]);kind=sys.argv[2];n=int(sys.argv[3]);shape=sys.argv[4]
q=flat25.generate(p,kind,8,False,0.25 if shape!='flat' else 0.,n=n,fixed_span=20*8*1.60900435e-5,saddle=shape=='double')
q['shape']=shape;q['fixedDomain']=True
(p/'flat24.json').write_text(json.dumps(q,indent=2))
