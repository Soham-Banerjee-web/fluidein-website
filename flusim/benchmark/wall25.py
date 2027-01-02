"""Independent channel-DNS wall-law screening, not full turbulence closure validation."""
import sys,json,math,hashlib,re
from pathlib import Path
import numpy as np
def spalding(y,k=.41,E=9.8):
    lo,hi=0.,max(50.,y)
    for _ in range(80):
        u=(lo+hi)/2;x=k*u
        value=math.inf if x>700 else u+(math.exp(x)-1-x-x*x/2-x*x*x/6)/E
        if value>y:hi=u
        else:lo=u
    return (lo+hi)/2
def reference(p):
    txt=p.read_text();d=np.loadtxt(p,comments='%')
    assert d.shape[1]>=3 and d.shape[0]>100 and np.all(np.diff(d[:,1])>0),'Invalid reference profile'
    def get(key):return float(re.search(key+r'\s*=\s*([0-9.eE+-]+)',txt)[1])
    return d,get('Kinematic Viscosity.*?'),get('Friction vel.*?'),get('Avg streamwise vel.*?')
def screen(p):
    d,nu,ut,bulk=reference(p);out={}
    for name,fn in [('log',lambda y:math.log(9.8*y)/.41),('spalding',spalding)]:
        # Restrict comparison to nominal equilibrium-layer region.
        mask=(d[:,1]>=30)&(d[:,1]<=100)&(d[:,0]<=.2);a=d[mask]
        pred=np.array([fn(y) for y in a[:,1]]);err=(pred-a[:,2])/a[:,2]
        out[name]=dict(samples=len(a),meanAbsRelativeError=float(np.abs(err).mean()),maxAbsRelativeError=float(np.abs(err).max()),passed=bool(len(a)>=5 and np.abs(err).mean()<=.05))
    return dict(reference=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),ReTau=ut/nu,nu=nu,uTau=ut,bulk=bulk,wallLawScreen=out,scope='independent DNS equilibrium wall-law screen only; not RANS or separated-flow validation',productionEnabled=False)
if __name__=='__main__':
    out=[screen(Path(x)) for x in sys.argv[1:]]
    print(json.dumps(out,indent=2))
    if not all(any(v['passed'] for v in r['wallLawScreen'].values()) for r in out):sys.exit(1)
