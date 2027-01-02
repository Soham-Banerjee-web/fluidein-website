"""Check that the active water path and two overlapping regions survive hole cutting."""
import sys, re, json
from pathlib import Path
import numpy as np
from scipy.ndimage import label
from overlap32 import PLANS

def field(path,n):
    data=path.read_text()
    m=re.search(r'internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^()]*)\)\s*;',data)
    if not m or int(m[1])!=n:raise ValueError('Missing or invalid cell field '+str(path))
    v=np.fromstring(m[2],sep=' ')
    if len(v)!=n or not np.isfinite(v).all() or not np.all((v==0)|(v==1)):raise ValueError('Corrupt binary mask')
    return v>0

def diagnose(mask,dims):
    bg=int(np.prod(dims))
    if len(mask)<=bg:raise ValueError('Missing overset region')
    water=mask[:bg].reshape(dims)
    ids,n=label(water)
    if n:
        sizes=np.bincount(ids.ravel());big=1+np.argmax(sizes[1:])
        connected=ids==big
    else:connected=np.zeros_like(water)
    # Both end patches and the first fluid layer over the hull must remain live.
    inlet=connected[0].mean();outlet=connected[-1].mean()
    wall=connected[:,:,0].mean()
    return dict(inletFraction=float(inlet),outletFraction=float(outlet),wallFraction=float(wall),
                components=int(n),isolated=int((water&~connected).sum()),activeBackground=int(water.sum()),
                activeShell=int(mask[bg:].sum()),shellFraction=float(mask[bg:].mean()),
                backgroundLayers=[int(a) for a in water.sum(axis=(0,1))],
                pathPresent=bool(min(inlet,outlet,wall)>.99 and mask[bg:].mean()>.95 and n==1))

def inspect(root,t):
    p=json.loads((root/'pilot.json').read_text())
    mask=field(root/t/'cellMask',p['cells'])
    dims=PLANS[p['plan']][:3]
    if int(np.prod(dims))!=p['backgroundCells']:raise ValueError('Wrong grid dimensions')
    report=diagnose(mask,dims)
    report.update(time=t,plan=p['plan'],inactive=int((~mask).sum()),donorAuditComplete=False)
    print('MASK32',json.dumps({k:v for k,v in report.items() if k!='backgroundLayers'}))
    (root/('mask32-'+t+'.json')).write_text(json.dumps(report,indent=2))
    return report

if __name__=='__main__':
    if not inspect(Path('fin30'),sys.argv[1])['pathPresent']:raise SystemExit('Disconnected overlap')

