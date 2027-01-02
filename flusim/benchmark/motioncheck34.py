"""Offline pose sensitivity for the reference inverse-distance search grid.

The neutral mask is an independent calibration check. Predicted wall-box
overlaps at other poses flag cells for a native trial. They are not native
results, collisions with a physical solid, or computed fluid loads.
"""
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import hull33
from gate32 import read,require

ORIGIN=np.array([-1.09,-.46,-.30])
STEP=.001

def classifier(x,f):
    v=x[f,0]
    a,b=np.floor((v.min(1)-ORIGIN)/STEP),np.floor((v.max(1)-ORIGIN)/STEP)
    center=(a+b)*.5
    tree=cKDTree(center)
    radius=np.linalg.norm(b-a,axis=1).max()*.5
    def query(y,z):
        h=np.concatenate(list(hull33.slabs(y,z)))
        p=y.reshape(-1,3)[h]
        lo,hi=np.floor((p.min(1)-ORIGIN)/STEP),np.floor((p.max(1)-ORIGIN)/STEP)
        c=(lo+hi)*.5;r=np.linalg.norm(hi-lo,axis=1)*.5+radius+1e-6
        adj=tree.query_ball_point(c,r)
        left=np.repeat(np.arange(len(c)),np.fromiter(map(len,adj),dtype=int))
        right=np.fromiter((j for row in adj for j in row),dtype=int)
        hits=((hi[left]>=a[right])&(lo[left]<=b[right])).all(1)
        return np.unique(left[hits])
    return query

def predict(blocks,source,observed=None):
    query=classifier(*blocks['hull'][:2])
    result={}
    for k,(x,f,_) in blocks.items():
        if k=='hull':continue
        hinge=read(source/'condition.json')['hinges'][k];p=np.array(hinge['pivot'])
        result[k]={}
        for angle in (0.,-5.,5.,-2.5,2.5,-.092,.092):
            R=Rotation.from_rotvec(np.deg2rad(angle)*np.array(hinge['axis']))
            y=R.apply(x.reshape(-1,3)-p).reshape(x.shape)+p if angle else x
            ids=query(y,f)
            if angle==0 and observed is not None:
                require(np.array_equal(ids,observed[k]),'Neutral voxel screen does not reproduce native hole IDs for '+k)
            result[k][str(angle)]=dict(count=len(ids),columns=len(np.unique(ids//(x.shape[1]-1))),examples=ids[:3].tolist())
        print('POSE34',k,{n:r['count'] for n,r in result[k].items()},flush=True)
    return result

def screen(blocks,q,source,mask):
    require(q['design']=='collars34' and q['nativeMeshOK'] and len(mask)==q['cells'],
            'Expected a qualified neutral grid and full inverse-distance cell map')
    observed={k:np.flatnonzero(mask[a:b]==2) for k,(a,b) in q['ranges'].items() if k!='hull'}
    forecast=predict(blocks,source,observed)
    return dict(meshSha256=q['meshSha256'],searchSpacingM=STEP,neutralMaskMatched=True,
                estimatedBoxContacts=forecast,solverQualified=False,
                scope='Independent inverse-distance lattice screen. Counts refer to control cells whose discretised bounds meet hull-wall boxes. Examples use zero-based local cell IDs. Nonzero poses were not run in OpenFOAM. Does not apply to volume weighting.')

if __name__=='__main__':
    from pathlib import Path
    import json,bridge33,focus33,trace34
    p=Path('vehicle33')
    points,faces,q=bridge33.read_geometry(p)
    require(q['meshSha256']==focus33.digest(p/'constant/polyMesh'),'Geometry changed before screen')
    mask=np.fromfile(p/'compare/inverse/native33.mask',np.uint8)
    result=screen(trace34.blocks(points,faces,q),q,Path('sweepCase'),mask)
    (p/'motioncheck34.json').write_text(json.dumps(result,indent=2,allow_nan=False))
