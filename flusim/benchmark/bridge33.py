"""Screen the reciprocal transfer band using actual background cell centroids."""
from pathlib import Path
import json,sys,re
import numpy as np
from scipy.spatial import cKDTree
from gate32 import read,require
import surface20,hull33,mesh33
from elliptic23 import FACES

def centre(v):
    # Polyhedral centroids from signed face pyramids, matching the mesh optimiser.
    faces=v[:,list(FACES)]
    mid=faces.mean(2);u=faces-mid[:,:,None]
    r=np.cross(u,np.roll(u,-1,axis=2));a=r.sum(2)*.5
    w=(r*a[:,:,None]).sum(-1)
    fc=mid+((u+np.roll(u,-1,axis=2))*w[:,:,:,None]).sum(2)/(6*(a*a).sum(-1)[:,:,None])
    origin=fc.mean(1);vol=(a*(fc-origin[:,None])).sum(-1)
    require(vol.min()>0,'Nonpositive face pyramid')
    return origin+.75*((fc-origin[:,None])*vol[:,:,None]).sum(1)/vol.sum(1)[:,None]

def candidates(boxes,points):
    """Reject only points outside every possible donor AABB, with a 10 nm buffer."""
    lo=boxes.min(1)-1e-8;hi=boxes.max(1)+1e-8
    c=(lo+hi)*.5
    result=np.zeros(len(points),dtype=bool)
    tree=cKDTree(points)
    for j in range(0,len(c),1024):
        sl=slice(j,j+1024)
        nearby=tree.query_ball_point(c[sl],np.linalg.norm(hi[sl]-c[sl],axis=1))
        for b,ids in enumerate(nearby,j):
            if len(ids):
                result[ids]|=((lo[b]<=points[ids])&(points[ids]<=hi[b])).all(1)
    return result

def next_ring(frontier,previous,neighbors,nr):
    """Grow a face-adjacent ring, excluding the previous and current sets."""
    layers=frontier%nr
    radial=np.r_[frontier[layers>0]-1,frontier[layers<nr-1]+1]
    across=(neighbors[frontier//nr]*nr+layers[:,None]).ravel()
    return np.setdiff1d(np.r_[radial,across],np.r_[previous,frontier])

def inspect(points,faces,meta,source):
    g=meta['regions']['hull'];nr=g['radialLayers'];n=g['cells']
    wall=faces['hull'][:,::-1]
    require(len(wall)==g['wallFaces'] and not np.any(wall%(nr+1)),'Unexpected background numbering')
    f=wall//(nr+1)
    _,i,j=mesh33.topology(f,1)[0]
    a=np.r_[i,j];b=np.r_[j,i];neighbors=b[np.argsort(a)].reshape(-1,4)
    cc=np.empty((n,3));idx=0
    for k in range(0,len(wall),200):
        base=(wall[k:k+200,None,:]+np.arange(nr)[None,:,None]).reshape(-1,4)
        h=np.c_[base,base+1]
        # The control grid is wholly inside this rectangle plus one neighbour.
        v=points[h];rough=v.mean(axis=1)
        close=np.all((rough>[-1.13,-.5,-.35])&(rough<[-.05,.5,.46]),axis=1)
        if close.any():rough[close]=centre(v[close])
        cc[idx:idx+len(h)]=rough
        idx+=len(h)
    require(idx==n,'Missing background cells')
    report={}
    for name in mesh33.PARTS[1:]:
        p,t,_=surface20.read(source/'constant/triSurface'/(name+'.stl'))
        p=np.asarray(p);mid=(p.min(0)+p.max(0))*.5
        todo=np.flatnonzero(((cc>p.min(0))&(cc<p.max(0))).all(1))
        rays=cc[todo]-mid
        radius=np.linalg.norm(hull33.project((p-mid)[np.array(t)],rays),axis=1)
        interior=todo[np.linalg.norm(rays,axis=1)<radius-1e-8]
        require(len(interior) and (interior%nr).min()>0 and (interior%nr).max()<nr-1,'Invalid interior sampling')
        other=np.c_[interior+1,interior-1,neighbors[interior//nr]*nr+(interior%nr)[:,None]]
        first=np.repeat(interior,6);second=other.ravel()
        select=~np.isin(second,interior)
        first,second=first[select],second[select]
        ids,inv=np.unique(second,return_inverse=True)
        count=meta['regions'][name]['radialLayers']
        shell=(faces[name][:,::-1][:,None,:]+np.arange(count)[None,:,None]).reshape(-1,4)
        boxes=points[np.c_[shell,shell+1]]
        possible=candidates(boxes,cc[ids])
        from donor33 import locate
        hits,err=locate(boxes,cc[ids])
        unmatched=int((hits<0).sum())

        # A second exterior layer measures overlap margin. It is not a replacement
        # for live donor checks and does not affect the primary coverage verdict.
        outer=next_ring(ids,interior,neighbors,nr)
        near=cc[outer]
        require(((near>[-1.13,-.5,-.35])&(near<[-.05,.5,.46])).all(),'Ring outside fine test volume')
        ids2,_=locate(boxes,near)
        far_ids=outer[ids2<0]
        cell_axis=np.r_[ids[ids%nr>0]-1,ids[ids%nr<nr-1]+1]
        outside=dict(centres=len(outer),unmatched=int(len(far_ids)),
                     radialNeighboursMissing=int(np.isin(far_ids,cell_axis).sum()),
                     examples=cc[far_ids][:2].tolist())
        misses=~possible[inv]
        far=cc[ids[~possible]]
        require(not len(far) or np.all((far>[-1.13,-.5,-.35])&(far<[-.05,.5,.46])),'Centroid outside fine test volume')
        examples=[dict(interiorId=int(a),exteriorId=int(b),interiorCentre=cc[a].tolist(),exteriorCentre=cc[b].tolist())
                  for a,b in zip(first[misses][:3],second[misses][:3])]
        report[name]=dict(insideSTL=len(interior),crossingPairs=len(first),externalNeighbours=len(ids),
            uncoveredPairs=int(misses.sum()),noPossibleDonor=int((~possible).sum()),secondRing=outside,unmatchedTrilinear=unmatched,unmatchedCentres=cc[ids[hits<0]][:10].tolist(),examples=examples)
        print('BAND33',name,len(interior),len(first),int(misses.sum()),int((~possible).sum()),unmatched,flush=True)
    return dict(meshSha256=meta['meshSha256'],parts=report,boxCoverage=not any(x['noPossibleDonor'] for x in report.values()),
                complete=not any(x['unmatchedTrilinear'] or x['noPossibleDonor'] for x in report.values()),
                scope='STL interior to exterior background face pairs. A box hit is necessary but insufficient for a geometric donor. Native masks and weights remain mandatory.')

def read_geometry(root):
    path=root/'constant/polyMesh';meta=read(root/'assembly33.json')
    p=(path/'points').read_bytes().split(b'\n(\n',1)[1].translate(None,b'()')
    points=np.fromstring(p,sep=' ').reshape(-1,3)
    require(len(points)==meta['points'],'Point count mismatch')
    patches={tag:(int(n),int(start)-meta['internalFaces']) for tag,n,start in re.findall(
        r'(\w+) \{ type \w+; nFaces (\d+); startFace (\d+);',(path/'boundary').read_text())}
    with (path/'faces').open('rb') as file:
        file.seek(-min(file.seek(0,2),72*(meta['faces']-meta['internalFaces']+1)),2)
        text=file.read().splitlines()
    n=meta['faces']-meta['internalFaces']
    faces=np.fromstring(b'\n'.join(text[-n-1:-1]).replace(b'4(',b' ').replace(b')',b' '),dtype=np.int32,sep=' ').reshape(n,4)
    return points,{k:faces[a:a+m] for k,(m,a) in patches.items()},meta

if __name__=='__main__':
    root=Path(sys.argv[1])
    report=inspect(*read_geometry(root),Path(sys.argv[2]))
    (root/'bridge33.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    require(report['complete'],'Background faces cross the control without an available receiver band')
