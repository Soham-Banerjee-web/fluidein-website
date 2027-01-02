"""Reconstruct the donor-free front on the background mesh at native cell IDs."""
from pathlib import Path
import json,csv
import numpy as np
import mesh33,bridge33
from gate32 import read,require
from scipy.spatial import cKDTree

def adj4(f):
    _,a,b=mesh33.topology(f,1)[0]
    owners=np.r_[a,b]
    return np.r_[b,a][np.argsort(owners)].reshape(-1,4)

def neighbors(ids,adj,nr):
    r=ids%nr
    return np.c_[np.where(r>0,ids-1,ids),np.where(r<nr-1,ids+1,ids),adj[ids//nr]*nr+r[:,None]]

def boundary(mask,adj,nr):
    ids=np.flatnonzero(mask)
    dst=neighbors(ids,adj,nr).ravel();src=np.repeat(ids,6)
    outer=~mask[dst]
    return src[outer],dst[outer]

def centres(x,f,ids):
    nr=x.shape[1]-1
    cols=f[ids//nr]
    vertices=x[cols,(ids%nr)[:,None]]
    return bridge33.centre(np.concatenate([vertices,x[cols,(ids%nr+1)[:,None]]],axis=1))

def rings(holes,adj,nr):
    src,dst=boundary(holes,adj,nr)
    one=np.unique(dst)
    two=bridge33.next_ring(one,np.flatnonzero(holes),adj,nr)
    return src,dst,one,two

def trace(x,f,controls,stages,mask,directory):
    nr=x.shape[1]-1;n=len(f)*nr
    adj=adj4(f)
    patch,after,counts=[np.asarray(stages[tag]).reshape(-1) for tag in
           ('allCellTypes_patch','allCellTypes_hole','allStencil_hole')]
    require(all(len(k)==n for k in [patch,after,counts,mask]) and counts.min()>=0,'Incomplete stage map')
    holes=after==2
    require(holes.any() and not holes.reshape(-1,nr)[:,[0,-1]].any(),'Invalid initial hole cut')
    a,b,first,second=rings(holes,adj,nr)
    require(len(first)>0 and len(second)>0,'Empty hole perimeter')
    blocked=counts==0
    focus=np.unique(np.r_[a,b,second])
    cc=centres(x,f,focus)
    dist=[]
    for y,g,_ in controls.values():
        dist.append(cKDTree(y[g,0].mean(axis=1)).query(cc)[0])
    labels=np.array(list(controls))[np.argmin(dist,axis=0)]
    def part(ids):return labels[np.searchsorted(focus,ids)]
    def pos(ids):return cc[np.searchsorted(focus,ids)]
    leak=blocked[b]
    # All radial directions are tested with explicit face adjacency.
    # A complete radial path is a sufficient witness, not a required one.
    exposed=(blocked & ~holes & (mask==2)).reshape(-1,nr)
    inward=np.logical_and.accumulate(exposed,axis=1).ravel()
    outward=np.logical_and.accumulate(exposed[:,::-1],axis=1)[:,::-1].ravel()
    groups={};breaks=0
    with open(directory/'firstBreaks34.csv','w',newline='') as stream:
        out=csv.writer(stream)
        out.writerow(['component','insideCell','outsideCell','x_m','y_m','z_m','neighbour_x_m','neighbour_y_m','neighbour_z_m',
                      'nativeDonorCount','finalType','throughToHull','throughToOuterBoundary'])
        for name in controls:
            match=(part(a)==name)
            i=a[leak&match];j=b[leak&match]
            one=first[part(first)==name];two=second[part(second)==name]
            groups[name]=dict(boundaryFaces=int(match.sum()),first=len(one),firstWithoutCandidate=int(blocked[one].sum()),
                  second=len(two),secondWithoutCandidate=int(blocked[two].sum()),brokenFaces=len(i),
                  radialToHull=int(inward[j].sum()),radialToFarField=int(outward[j].sum()))
            for left,right,l,r in zip(i,j,pos(i),pos(j)):
                out.writerow([name,left,right,*l,*r,counts[right],mask[right],int(inward[right]),int(outward[right])])
            breaks+=len(i)
    with open(directory/'uncoveredRings34.csv','w',newline='') as stream:
        out=csv.writer(stream)
        out.writerow(['component','layer','cell','x_m','y_m','z_m','nativeDonorCount','finalType'])
        for layer,ring in enumerate((first,second),1):
            missing=ring[blocked[ring]]
            for tag,i,xyz in zip(part(missing),missing,pos(missing)):
                out.writerow([tag,layer,i,*xyz,counts[i],mask[i]])
    rec=dict(initial=int((patch==2).sum()),afterFill=int(holes.sum()),final=int((mask==2).sum()),
             brokenFaces=breaks,parts=groups,exampleIds=b[leak][:8].tolist(),
             scope='Every face crossing the filled native cut into a cell with zero initial donors. Zero-based IDs. Radial paths require only exterior final holes with zero candidates.')
    (directory/'trace34.json').write_text(json.dumps(rec,indent=2,allow_nan=False))
    print('TRACE34',rec,flush=True)
    return rec

def blocks(points,faces,meta,pair=None):
    table={}
    parts=mesh33.PARTS if pair is None else ('hull',pair)
    require((pair is None or pair in mesh33.PARTS[1:]) and set(meta['regions'])==set(parts),'Wrong mesh regions')
    for name in parts:
        k=meta['regions'][name]
        ids,inv=np.unique(faces[name][:,::-1],return_inverse=True)
        x=points[ids[:,None]+np.arange(k['radialLayers']+1)]
        table[name]=(x,inv.reshape(-1,4),k)
    return table

if __name__=='__main__':
    root=Path('vehicle33')
    points,faces,meta=bridge33.read_geometry(root)
    table=blocks(points,faces,meta)
    x,f,g=table.pop('hull')
    trace(x,f,table,np.load(root/'native33.stages.npz'),np.fromfile(root/'native33.mask',np.uint8)[:g['cells']],root)
