"""Audit the serial OpenFOAM stencil at rest. No solved fields required."""
import json,hashlib
from pathlib import Path
import numpy as np
from gate32 import require,read
import mesh33

def probe(root,trial=None,pair=None):
    evidence=root if trial is None else trial
    q=read(root/'assembly33.json')
    require(q['nativeMeshOK'] and q['overlap']['complete'] and not any(q['faceWarnings'].values()),'Unqualified mesh')
    digest=hashlib.sha256()
    for p in sorted((root/'constant/polyMesh').iterdir()):
        if p.name not in ('boundary','cellZones','faces','neighbour','owner','points'):continue
        with p.open('rb') as f:
            for chunk in iter(lambda:f.read(1<<20),b''):digest.update(chunk)
    require(digest.hexdigest()==q['meshSha256'],'Mesh changed before probe')
    types=np.fromfile(evidence/'native33.mask',dtype=np.uint8)
    require(len(types)==q['cells'] and types.max()<=3,'Classification length or type mismatch')
    zone=np.full(q['cells'],-1,dtype=np.int32)
    stats={}
    parts=mesh33.PARTS if pair is None else ('hull',pair)
    if pair is not None:
        require(pair in mesh33.PARTS[1:] and q['design']=='isolated-pair','Not an isolated trial')
    require(set(q['ranges'])==set(parts) and set(q['regions'])==set(parts),'Unexpected stencil regions')
    for j,name in enumerate(parts):
        a,b=q['ranges'][name];zone[a:b]=j
        t=types[a:b].reshape(-1,q['regions'][name]['radialLayers'])
        r=dict(solved=int((t==0).sum()),receivers=int((t==1).sum()),holes=int((t==2).sum()),other=int((t==3).sum()),
               maskedWall=int((t[:,0]!=0).sum()),columns=len(t))
        if j:
            active=(t[:,-1]==1)|((t[:,-1]==2)&(t[:,-2]==1))
            r['badColumns']=int((~(active&(t[:,:-2]==0).all(1)&((t==1).sum(1)==1))).sum())
        else:
            r['maskedFarField']=int((t[:,-1]!=0).sum())
            r['allHoleColumns']=int((t==2).all(axis=1).sum())
        stats[name]=r
    require(zone.min()==0,'Zones incomplete')
    seen=np.zeros(len(types),dtype=bool);peak=0.;rows=0
    bad=dict(empty=0,negativeWeight=0,sumError=0,holeDonor=0,onlyInterpolatedDonors=0,noCrossZoneDonor=0,noSolvedCrossZoneDonor=0)
    with (evidence/'native33.donors').open() as data:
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
            cross=zone[used]!=zone[i]
            bad['noCrossZoneDonor']+=int(not cross.any())
            bad['noSolvedCrossZoneDonor']+=int(not (cross & (types[used]==0)).any())
    require(rows>0 and np.array_equal(seen,types==1),'Incomplete receiver rows')
    ok=not any(bad.values()) and all(r['solved'] and r['receivers'] and not r['other'] and not r['maskedWall']
        and not r.get('badColumns') and not r.get('maskedFarField') for r in stats.values()) and stats['hull']['holes']>0
    report=dict(meshSha256=q['meshSha256'],passed=bool(ok),zones=stats,violations=bad,
                evaluatedReceivers=rows,maxPartitionError=peak,solverQualified=False,
                scope='Native cell classification and weights at rest. No motion, pressure solve or conservation result.')
    # Docker owns the subdirectories. Only write reports into the extracted
    # runner-owned root. Keep solver-produced evidence read-only.
    out=root/('stencil33.json' if trial is None else 'stencil33-'+trial.name+'.json')
    out.write_text(json.dumps(report,indent=2,allow_nan=False))
    print('STENCIL33',report)
    require(ok,'Unqualified native interpolation')
def trials(root):
    result={}
    for name in ['local','tracking','volume']:
        folder=root/'trials'/name
        try:
            require((folder/'status').read_text().strip()=='0','Native probe execution failed')
            probe(root,folder)
            result[name]=dict(passed=True)
        except (ValueError,OSError) as e:
            result[name]=dict(passed=False,error=str(e))
    print('TRIAL33',result)
    (root/'comparison33.json').write_text(json.dumps(result,indent=2))
    require(any(r['passed'] for r in result.values()),'No qualified interpolation trial')

if __name__=='__main__':
    root=Path('vehicle33')
    if (root/'trials').is_dir():trials(root)
    else:probe(root)
