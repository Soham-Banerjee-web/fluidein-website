"""Reassemble the qualified static grid and rotate each collar about its actual hinge.

This test uses a different static grid for each sample. No physical clock,
loads or dynamic overset interpolation are involved.
"""
import sys,json
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
from gate32 import read,require
import surface20,bridge33,trace34,mesh33,focus33,donor33,hull33,elevator34

def rotate(points,hinge,angle):
    axis=np.array(hinge['axis'])
    origin=np.array(hinge['pivot'])
    require(np.isfinite(origin).all() and abs(np.linalg.norm(axis)-1)<1.e-10,'Invalid hinge')
    r=Rotation.from_rotvec(axis*np.deg2rad(angle))
    return r.apply(points.reshape(-1,3)-origin).reshape(points.shape)+origin

def prepare(root,source,archive,angle):
    require(angle in (-5.,-.092,0.,.092,5.),'Unsupported static sample')
    m=read(source/'condition.json')
    parent=read(archive/'assembly33.json')
    tested=read(archive/'compare34.json')
    points,faces,base=bridge33.read_geometry(root)
    require(base['meshSha256']==parent['baseMeshSha256']==focus33.digest(root/'constant/polyMesh') and
            base['nativeMeshOK'] and base['design']=='standard' and
            parent['archiveSha256']==base['archiveSha256']==m['archiveSha256'] and
            m['condition']==parent['condition']==base['condition'],'Mismatched source')
    require(parent['design']=='collars34' and parent['nativeMeshOK'] and
            tested['meshSha256']==parent['meshSha256'] and 'inverse' in tested['staticEligible'] and
            all(r['passed'] for r in tested['methods'].values()),'Failed neutral control case')
    blocks=trace34.blocks(points,faces,base)
    plan=m['mesh']['wallPlan13']
    with np.load(archive/'native33.collars.npz',allow_pickle=False) as npz:
        if 'hull' in npz:
            x=npz['hull']
            g=parent['regions']['hull']
            _,f=hull33.ring_grid(g['panels'],g['axialIntervals'])
        else:
            # First-generation artifacts only stored the four appendages.
            # Regeneration must still reproduce every byte of the parent grid.
            x,f,_=hull33.generate(source,24,72,1.,(.35,.60),60*plan['nu']/plan['frictionVelocity'])
        blocks['hull']=x,f,parent['regions']['hull']
        for name in mesh33.PARTS[1:]:
            blocks[name]=npz[name],blocks[name][1],parent['regions'][name]
    # Compare all six OpenFOAM grid files byte for byte via their aggregate digest.
    mesh33.native(root,blocks)
    rebuilt=focus33.digest(root/'constant/polyMesh')
    require(rebuilt==parent['meshSha256'],'Neutral grid not reproduced. Got '+rebuilt+' expected '+parent['meshSha256'])
    print('POSE34 reproduced',parent['meshSha256'],flush=True)
    if angle==0:
        # Restore the byte-identical parent only to repeat isolated checks.
        (root/'assembly33.json').write_text(json.dumps(parent,indent=2,allow_nan=False))
        return
    p,t,_=surface20.read(source/'constant/triSurface/hull.stl')
    tri=np.asarray(p)[np.asarray(t)]
    margin={}
    for name in mesh33.PARTS[1:]:
        y,g,r=blocks[name]
        z=rotate(y,m['hinges'][name],angle)
        pts=z.reshape(-1,3)
        gap=np.linalg.norm(pts,axis=1)-np.linalg.norm(hull33.project(tri,pts),axis=1)
        require(gap.min()>0,'A control point crosses the source hull')
        margin[name]=float(gap.min())
        blocks[name]=z,g,{k:r[k] for k in ('cells','wallFaces','radialLayers')}
    w=rotate(elevator34.WITNESS,m['hinges']['part_elevator'],angle)
    coverage=donor33.assess(blocks)
    require(coverage['complete'],'Missing geometric background host')
    q=mesh33.native(root,blocks)
    require(q['ranges']==parent['ranges'] and q['cells']==parent['cells'],'Topology changed')
    q.update(design='rigid-snapshot34',regions={k:v[2] for k,v in blocks.items()},
             parentMeshSha256=parent['meshSha256'],meshSha256=focus33.digest(root/'constant/polyMesh'),
             archiveSha256=parent['archiveSha256'],angleDeg=angle,elevatorWitnessM=w.tolist(),
             minimumRadialClearanceM=margin,overlap=coverage,nativeMeshOK=False,solverQualified=False,
             scope='Static, simultaneous rotation of all four collars about their signed hinge axes. No flow solve.')
    (root/'assembly33.json').write_text(json.dumps(q,indent=2,allow_nan=False))
    print('POSE34',angle,q['meshSha256'],margin,flush=True)
if __name__=='__main__':
    prepare(Path('vehicle33'),Path('sweepCase'),Path('neutral34'),float(sys.argv[1]))
