"""Trial localisation on the accepted standard geometry. Preserve all control points."""
from pathlib import Path
import hashlib,json
import numpy as np
import donor33,bridge33,mesh33,hull33
from gate32 import read,require

def digest(path):
    sha=hashlib.sha256()
    for name in ('boundary','cellZones','faces','neighbour','owner','points'):
        with (path/name).open('rb') as stream:
            for chunk in iter(lambda:stream.read(1<<20),b''):sha.update(chunk)
    return sha.hexdigest()

def focus(root,source):
    m=read(source/'condition.json')
    points,faces,q=bridge33.read_geometry(root)
    path=root/'constant/polyMesh'
    require(q['nativeMeshOK'] and q['design']=='standard' and q['archiveSha256']==m['archiveSha256']
            and digest(path)==q['meshSha256'],'Wrong cached mesh')
    before=bridge33.inspect(points,faces,q,source)
    (root/'before33.json').write_text(json.dumps(before,indent=2,allow_nan=False))
    plan=m['mesh']['wallPlan13']
    x,f,g=hull33.generate(source,24,72,1.,(.35,.60),60*plan['nu']/plan['frictionVelocity'])
    require(np.array_equal(f*73,faces['hull'][:,::-1]),'Hull vertex addressing changed')
    nc=x.size//3
    require(np.all(faces['part_rudder']>=nc),'Unexpected control offsets')
    points[:nc]=x.reshape(-1,3)
    g['estimatedYPlus']=(np.array(g['firstNormalMm'])*.0005*plan['frictionVelocity']/plan['nu']).tolist()
    q['regions']['hull']=g
    blocks={'hull':(x,f,g)}
    for name in mesh33.PARTS[1:]:
        wall=faces[name][:,::-1]
        ids,inv=np.unique(wall,return_inverse=True)
        n=q['regions'][name]['radialLayers']
        blocks[name]=(points[ids[:,None]+np.arange(n+1)],inv.reshape(-1,4),q['regions'][name])
    q['overlap']=donor33.assess(blocks)
    file=path/'points'
    with file.open('w') as out:
        out.write('FoamFile\n{ version 2.0; format ascii; class vectorField; object points; }\n'+str(len(points))+'\n(\n')
        np.savetxt(out,points,fmt='(%.17g %.17g %.17g)')
        out.write(')\n')
    q.update(baseMeshSha256=q['meshSha256'],meshSha256=digest(path),design='focused',nativeMeshOK=False)
    q.pop('quality',None);q.pop('faceWarnings',None)
    after=bridge33.inspect(points,faces,q,source)
    (root/'bridge33.json').write_text(json.dumps(after,indent=2,allow_nan=False))
    (root/'assembly33.json').write_text(json.dumps(q,indent=2,allow_nan=False))
    print('FOCUS33 box coverage before and after',before['boxCoverage'],after['boxCoverage'])
    require(after['boxCoverage'],'Missing donor boxes')
if __name__=='__main__':focus(Path('vehicle33'),Path('sweepCase'))
