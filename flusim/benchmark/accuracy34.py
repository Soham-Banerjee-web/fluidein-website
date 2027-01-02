"""Replay an affine field with the exported weights, without advancing flow."""
from pathlib import Path
import json
import numpy as np
import trace34,bridge33,proof34,focus33
from gate32 import require,read

def assess(table,q,mask,hits,lines):
    rows=[];own=[];donors=[];weights=[]
    for line in lines:
        z=line.split()
        require(len(z)>1 and len(z)%2==1,'Empty or malformed donor row')
        rows.append(int(z[0]))
        own.extend([len(rows)-1]*(len(z)//2))
        donors.extend(map(int,z[1::2]))
        weights.extend(map(float,z[2::2]))
    rows,own,donors,w=map(np.asarray,(rows,own,donors,weights))
    require(len(rows) and np.array_equal(np.sort(rows),np.flatnonzero(mask==1)),'Missing receiver')
    require(np.isfinite(w).all() and w.min()>=-1e-12 and
            donors.min()>=0 and donors.max()<len(mask) and (mask[donors[w>0]]<2).all(),'Invalid donor or weight')
    ids,inv=np.unique(np.r_[rows,donors],return_inverse=True)
    ctr=np.full((len(ids),3),np.nan)
    for name,(lo,hi) in q['ranges'].items():
        sel=np.flatnonzero((ids>=lo)&(ids<hi))
        for j in range(0,len(sel),10000):
            ix=sel[j:j+10000]
            ctr[ix]=trace34.centres(*table[name][:2],ids[ix]-lo)
    require(np.isfinite(ctr).all(),'Unmapped centre')
    t=ctr[inv[:len(rows)]]
    v=ctr[inv[len(rows):]]
    delta=np.column_stack([np.bincount(own,weights=w*u) for u in v.T])-t
    displacement=np.linalg.norm(delta,axis=1)*1000
    constant=abs(np.bincount(own,weights=w)-1.)
    host=np.bincount(own,weights=w*(donors==hits[rows[own]]))
    indirect=np.bincount(own,weights=w*(mask[donors]==1))
    def stats(sel):
        require(sel.any(),'Empty interpolation sample')
        err=displacement[sel]
        return dict(count=int(sel.sum()),constantMaxAbs=float(constant[sel].max()),
                    rowsUsingCalculatedHost=int((host[sel]>0).sum()),
                    rowsUsingInterpolatedInputs=int((indirect[sel]>0).sum()),
                    maxWeightOnInterpolatedInputs=float(indirect[sel].max()),
                    rmsMm=float(np.sqrt(np.mean(err**2))),medianMm=float(np.median(err)),
                    p95Mm=float(np.quantile(err,.95)),maxMm=float(err.max()),worstCell=int(rows[sel][np.argmax(err)]))
    return dict(allRows=stats(rows>=0),byReceiver={k:stats((rows>=a)&(rows<b)) for k,(a,b) in q['ranges'].items()},
                meshSha256=q['meshSha256'],solverQualified=False,
                scope='Single stencil application to the three coordinate fields. Distances in mm are norms of reconstructed-minus-true centre coordinates. This tests linear reproduction only.')

if __name__=='__main__':
    root=Path('vehicle33')
    p,f,q=bridge33.read_geometry(root)
    tag=read(root/'compare34.json')
    require(tag['meshSha256']==q['meshSha256']==focus33.digest(root/'constant/polyMesh'),'Unsealed grid')
    table=trace34.blocks(p,f,q)
    for method in tag['staticEligible']:
        require(method in ('inverse','volume'),'Unknown method')
        path=root/'compare'/method
        mask=np.fromfile(path/'native33.mask',np.uint8)
        hits=proof34.lookup(np.loadtxt(path/'native33.coverage',dtype=np.int64,ndmin=2),mask)
        with (path/'native33.donors').open() as s:result=assess(table,q,mask,hits,s)
        (path/'accuracy34.json').write_text(json.dumps(result,indent=2,allow_nan=False))
        print('AFFINE34',method,result['allRows'])

