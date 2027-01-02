"""Optional, offline geometric overlap sweep. Start from a verified standard grid."""
from pathlib import Path
import json,sys
import numpy as np
from gate32 import read,require
import mesh33,hull33,focus33,bridge33,donor33

TRIALS={
    'standard':mesh33.DESIGNS['standard'],
    'focused':(24,72,1.,(.35,.60)),
    'dense':mesh33.DESIGNS['dense'],
    'concentrated':(36,96,1.35,(.53,.69)),
}

def measure(points,faces,meta,source,trial):
    m=read(source/'condition.json')
    require(m['archiveSha256']==meta['archiveSha256'] and meta['design']=='standard'
            and meta['nativeMeshOK'],'Mismatched source geometry')
    plan=m['mesh']['wallPlan13']
    n,nr,axial,focus=TRIALS[trial]
    x,f,h=hull33.generate(source,n,nr,axial,focus,first=60*plan['nu']/plan['frictionVelocity'])
    blocks={'hull':(x,f,h)}
    wall={'hull':f[:,::-1]*(nr+1)}
    total=x.size//3
    for k in mesh33.PARTS[1:]:
        g=meta['regions'][k];depth=g['radialLayers']+1
        ids,inv=np.unique(faces[k][:,::-1],return_inverse=True)
        v=points[ids[:,None]+np.arange(depth)]
        local=inv.reshape(-1,4)
        blocks[k]=(v,local,g)
        wall[k]=total+local[:,::-1]*depth
        total+=v.size//3
    regions={k:b[2] for k,b in blocks.items()}
    cells=sum(g['cells'] for g in regions.values())
    require(cells<=m['mesh']['cellLimit'],'Budget exceeded')
    array=np.vstack([b[0].reshape(-1,3) for b in blocks.values()])
    if trial=='standard':
        require(np.allclose(array[:x.size//3],points[:x.size//3],atol=1e-10,rtol=0),'Base grid differs')
    # This sweep does not issue a native mesh digest or checkMesh result.
    band=bridge33.inspect(array,wall,{'meshSha256':None,'regions':regions},source)
    overlap=donor33.assess(blocks)
    return dict(trial=trial,panels=n,radialLayers=nr,axialFactor=axial,focus=focus,cells=cells,
                parentMeshSha256=meta['meshSha256'],band=band,fringe=overlap,solverQualified=False,
                scope='Reconstructed geometry only. No native stencil, motion, or flow result.')

if __name__=='__main__':
    root=Path('vehicle33')
    points,faces,meta=bridge33.read_geometry(root)
    require(focus33.digest(root/'constant/polyMesh')==meta['meshSha256'],'Base mesh changed')
    for name in sys.argv[1:] or TRIALS:
        q=measure(points,faces,meta,Path('sweepCase'),name)
        (root/('margin33-'+name+'.json')).write_text(json.dumps(q,indent=2,allow_nan=False))
