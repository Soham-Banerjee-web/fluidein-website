"""Cross-check native hole cutting, both directions of interpolation and the water path."""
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
    inlet=connected[0].mean();outlet=connected[-1].mean()
    wall=connected[:,:,0].mean()
    outside=all(np.all(a) for a in (connected[:,:, -1],connected[:,0,:],connected[:,-1,:]))
    return dict(inletFraction=float(inlet),outletFraction=float(outlet),wallFraction=float(wall),
                components=int(n),isolated=int((water&~connected).sum()),activeBackground=int(water.sum()),
                activeShell=int(mask[bg:].sum()),shellFraction=float(mask[bg:].mean()),
                pathPresent=bool(min(inlet,outlet,wall)==1 and outside and mask[bg:].mean()>.95 and n==1))

def compare(mask,flags,dims,expected):
    # OpenCFD 2606 writes interpolatedCells=0 on receivers, 1 elsewhere.
    # The structured body generator visits each face, then all six radial cells.
    bg=int(np.prod(dims))
    report=diagnose(mask,dims)
    if (len(mask)-bg)%6 or mask.shape!=flags.shape:raise ValueError('Wrong shell layout')
    receiver=mask&~flags
    counts=[int((mask&flags).sum()),int(receiver.sum()),int((~mask).sum())]
    radial=mask[bg:].reshape(-1,6)
    fringe=receiver[bg:].reshape(-1,6)
    # A receiver may shift one ring inwards as a result of native hole cutting.
    # Require all four inner layers solved, then exactly one transfer on every column.
    expectedBand=(radial[:,-1]&fringe[:,-1]&~fringe[:,-2])|(~radial[:,-1]&fringe[:,-2])
    valid=expectedBand&radial[:,:5].all(1)&~fringe[:,:4].any(1)
    bgReceivers=int(receiver[:bg].sum())
    report.update(maskCounts=counts,logCounts=expected,backgroundReceivers=bgReceivers,
                  shellReceivers=int(receiver[bg:].sum()),shellColumns=len(fringe),
                  cutOuterCells=int((~radial[:,-1]).sum()),invalidColumns=int((~valid).sum()),
                  firstInvalidColumns=np.flatnonzero(~valid)[:16].tolist(),
                  firstCutCells=np.flatnonzero(~mask[bg:])[:16].tolist(),
                  passed=bool(report['pathPresent'] and counts==expected and bgReceivers and
                              valid.all() and not (~mask&~flags).any()))
    return report

def gapReport(mask,flags,dims,ids):
    if len(set(ids))!=9 or min(ids)<0 or max(ids)>=dims[0]*dims[1]:
        raise ValueError('Invalid gap probe')
    bg=int(np.prod(dims))
    active=mask[:bg].reshape(-1,dims[2])[ids]
    receivers=active&~flags[:bg].reshape(-1,dims[2])[ids]
    levels=np.arange(dims[2])[None,:]
    last=np.where(~active,levels,dims[2]).min(1)
    first=np.where(receivers,levels,dims[2]).min(1)
    return dict(minLiveGapLayers=int(last.min()),minSolvedGapLayers=int(first.min()),
                gapTransfers=int((first<last).sum()),
                gapPassed=bool((last>=4).all() and (first>=2).all() and (first<last).all() and (last<dims[2]).all()))

def scan(root,prefix=False):
    p=json.loads((root/'pilot.json').read_text())
    dims=PLANS[p['plan']][:3]
    geometry=json.loads((root/'physical32.json').read_text())
    if not p.get('frame') or p['frame']!=geometry['frame'] or len(geometry['gapColumns'])!=p['steps']:
        raise ValueError('Missing reference frame or gap witness')
    if int(np.prod(dims))!=p['backgroundCells']:raise ValueError('Wrong grid dimensions')
    log=(root/('log.prefix' if prefix else 'log.solve')).read_text()
    n=1 if prefix else p['steps']
    series=[list(map(int,re.findall(r'(?m)^\s*'+k+r'\s*:\s*(\d+)',log))) for k in ('calculated','interpolated','hole')]
    if any(len(v)!=n for v in series):raise ValueError('Incomplete cell-count history')
    rows=[]
    for step,counts in enumerate(zip(*series),1):
        t=f'{step/10000:g}'
        m,i=[field(root/t/k,p['cells']) for k in ('cellMask','interpolatedCells')]
        status=compare(m,i,dims,list(counts))
        status.update(gapReport(m,i,dims,geometry['gapColumns'][step-1]))
        status['passed']=status['passed'] and status['gapPassed']
        rows.append(dict(time=t,**status))
    out=dict(plan=p['plan'],angle=p['angle'],moving=p['moving'],steps=n,rows=rows,
             allPassed=all(r['passed'] for r in rows),donorAuditComplete=False,
             scope='Native cell classifications and connectivity only. Interpolation weights are not exported.')
    (root/('mask32-prefix.json' if prefix else 'mask32.json')).write_text(json.dumps(out,indent=2,allow_nan=False))
    print('MASK32',n,next((r for r in rows if not r['passed']),rows[-1]))
    if not out['allPassed']:raise SystemExit('Unreconciled overset cells or disconnected water path')
    return out

if __name__=='__main__':scan(Path('fin30'),sys.argv[1]=='prefix')

