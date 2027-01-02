"""Audit the serial OpenFOAM stencil at rest. No solved fields required."""
import json,hashlib
from pathlib import Path
import numpy as np
from gate32 import require,read
import mesh33

def probe(root):
    q=read(root/'assembly33.json')
    require(q['nativeMeshOK'] and q['overlap']['complete'] and not any(q['faceWarnings'].values()),'Unqualified mesh')
    digest=hashlib.sha256()
    for p in sorted((root/'constant/polyMesh').iterdir()):
        if p.name not in ('boundary','cellZones','faces','neighbour','owner','points'):continue
        with p.open('rb') as f:
            for chunk in iter(lambda:f.read(1<<20),b''):digest.update(chunk)
    require(digest.hexdigest()==q['meshSha256'],'Mesh changed before probe')
    types=np.fromfile(root/'native33.mask',dtype=np.uint8)
    require(len(types)==q['cells'] and types.max()<=3,'Classification length or type mismatch')
    zone=np.full(q['cells'],-1,dtype=np.int32)
    stats={}
    for j,name in enumerate(mesh33.PARTS):
        a,b=q['ranges'][name];zone[a:b]=j
        t=types[a:b].reshape(-1,q['regions'][name]['radialLayers'])
        r=dict(solved=int((t==0).sum()),receivers=int((t==1).sum()),holes=int((t==2).sum()),other=int((t==3).sum()),
               maskedWall=int((t[:,0]!=0).sum()),columns=len(t))
        if j:
            active=(t[:,-1]==1)|((t[:,-1]==2)&(t[:,-2]==1))
            r['badColumns']=int((~(active&(t[:,:-2]==0).all(1)&((t==1).sum(1)==1))).sum())
        else:r['maskedFarField']=int((t[:,-1]!=0).sum())
        stats[name]=r
    require(zone.min()==0,'Zones incomplete')
    seen=np.zeros(len(types),dtype=bool);peak=0.;rows=0
    bad=dict(empty=0,negativeWeight=0,sumError=0,holeDonor=0,onlyInterpolatedDonors=0,noCrossZoneDonor=0)
    with (root/'native33.donors').open() as data:
        for line in data:
            parts=line.split();i=int(parts[0])
            require(len(parts)%2==1 and 0<=i<len(types) and types[i]==1 and not seen[i],'Invalid receiver')
            seen[i]=True;rows+=1
            ids=np.asarray(list(map(int,parts[1::2])),dtype=int)
            w=np.asarray(list(map(float,parts[2::2])))
            if not ids.size:bad['empty']+=1;continue
            require(np.isfinite(w).all() and ids.max()<len(types) and ids.min()>=0,'Invalid donor')
            err=abs(float(w.sum())-1.);peak=max(err,peak)
            used=ids[w>0]
            bad['sumError']+=int(err>1e-8);bad['negativeWeight']+=int(w.min()<-1e-12)
            bad['holeDonor']+=int((types[used]>=2).any())
            bad['onlyInterpolatedDonors']+=int(not (types[used]==0).any())
            bad['noCrossZoneDonor']+=int(not (zone[used]!=zone[i]).any())
    require(rows>0 and np.array_equal(seen,types==1),'Incomplete receiver rows')
    ok=not any(bad.values()) and all(r['solved'] and r['receivers'] and not r['other'] and not r['maskedWall']
        and not r.get('badColumns') and not r.get('maskedFarField') for r in stats.values()) and stats['hull']['holes']>0
    report=dict(meshSha256=q['meshSha256'],passed=bool(ok),zones=stats,violations=bad,
                evaluatedReceivers=rows,maxPartitionError=peak,solverQualified=False,
                scope='Native cell classification and weights at rest. No motion, pressure solve or conservation result.')
    (root/'stencil33.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    print('STENCIL33',report)
    require(ok,'Unqualified native interpolation')
if __name__=='__main__':probe(Path('vehicle33'))
