"""Seal the qualified survey grid and connectivity before a moving trial."""
import json, numpy as np
from pathlib import Path
from gate32 import read,require
import pose34,bridge33,trace34,focus33,verify34

def freeze():
    root=Path('vehicle33')
    ref=read(Path('evidence34.json'))
    require(verify34.review(ref)['methodsAtAllStaticSamples']==['volume'] and verify34.review_isolated(ref),'Unqualified static motion series')
    pose34.prepare(root,Path('sweepCase'),Path('neutral34'),0.)
    pts,faces,q=bridge33.read_geometry(root)
    require(q['meshSha256']==ref['neutral']['mesh']['meshSha256']==focus33.digest(root/'constant/polyMesh'),'Unrecognised parent grid')
    blocks=trace34.blocks(pts,faces,q)
    data={}
    for name,(x,f,_) in blocks.items():
        data[name]=x
        data[name+'_faces']=f
    target=Path('frozen35')
    target.mkdir(exist_ok=True)
    np.savez_compressed(target/'blocks.npz',**data)
    import hashlib
    sha=hashlib.sha256((target/'blocks.npz').read_bytes()).hexdigest()
    q['blocksSha256']=sha
    for k in ['condition','job']:
        q[k+'35']=read(Path('sweepCase')/(k+'.json')) if k=='condition' else {i:read(Path('sweepCase/job.json'))[i] for i in ['rho','nu']}
    q['condition35']={k:q['condition35'][k] for k in ['hinges','condition','archiveSha256']}
    (target/'mesh.json').write_text(json.dumps(q,allow_nan=False,indent=2))
    print('FROZEN35',q['cells'],q['meshSha256'],sha,q['job35'])
if __name__=='__main__':freeze()
