"""Compare identical iteration windows without replacing primary solver qualification."""
from pathlib import Path
from statistics import fmean
import json,hashlib,math,base64,gzip
from sweep_geometry import transpose,transform
def track(path,back):
    vs=[]
    for line in path.read_text().splitlines():
        s=line.split('#')[0].replace('(',' ').replace(')',' ').strip()
        if not s:continue
        t,*z=map(float,s.split())
        assert t==len(vs)+1 and len(z)==9 and all(map(math.isfinite,z))
        vs.append(transform(back,z[:3]))
    assert len(vs)==1450
    return {n:list(map(fmean,zip(*vs[n-30:n]))) for n in (1100,1450)}
for k in range(9):
    word='openfoam-diagnostics-'+str(k)+'-1.5'
    root=Path('raw')/word
    case=next(root.rglob('condition.json')).parent
    m=json.loads((case/'condition.json').read_text())
    back=transpose(m['bodyToWind'])
    data={'case':k,'loadAt1100':{},'loadAt1450':{},'hash':{}}
    for name,key in [('force.dat','forceN'),('moment.dat','momentNm')]:
        path=next((case/'postProcessing/hullForces').rglob(name))
        data['hash'][path.relative_to(case).as_posix()]=hashlib.sha256(path.read_bytes()).hexdigest()
        windows=track(path,back)
        for n in windows:data['loadAt'+str(n)][key]=windows[n]
    print('WINDOW:'+base64.b64encode(json.dumps(data,separators=(',',':')).encode()).decode())