"""Require two consecutive bidirectional overlap layers in the final native mask."""
from pathlib import Path
import json,csv
import numpy as np
from gate32 import require,read
import bridge33,hull33,donor33,mesh33,trace34,focus33
from scipy.spatial import cKDTree

def coverage(cells,valid,pts):
    """Map directly into the subset of calculated donor cells, including thin cells."""
    if not valid.any():return np.full(len(pts),-1,dtype=int)
    pos=np.flatnonzero(valid)
    ix,_=donor33.locate(cells[pos],pts)
    return np.where(ix<0,-1,pos[ix])

def audit(table,meta,mask,stages,dest,pair=None):
    x,f,g=table['hull'];nr=x.shape[1]-1
    count=g['cells']
    require(mask.shape==(meta['cells'],) and mask.max()<=3 and meta['ranges']['hull']==[0,count],'Invalid final mask')
    cut=stages['allCellTypes_hole'].ravel()==2
    native=stages['allStencil_hole'].ravel()
    require(len(cut)==count==len(native) and cut.any(),'Missing native cut')
    _,_,one,two=trace34.rings(cut,trace34.adj4(f),nr)
    edges=np.r_[one,two]
    cc=trace34.centres(x,f,edges)
    parts=mesh33.PARTS[1:] if pair is None else (pair,)
    require((pair is None or pair in mesh33.PARTS[1:]) and set(table)==set(meta['ranges'])=={'hull',*parts},'Wrong geometric regions')
    near=[]
    # Separate controls are well apart. Require each donor to be in its own block.
    for name in parts:
        a,b,_=table[name]
        near.append(cKDTree(a[b,0].mean(1)).query(cc)[0])
    which=np.argmin(near,axis=0)
    regions={};sets={};hullCells={};failures=[]
    def record(tag,l,row,pts,hit):
        for cell,p in zip(row[hit<0],pts[hit<0]):
            failures.append([name,tag,l,int(cell),*p.tolist()])
    for r,name in enumerate(parts):
        a,b,q=table[name];m=q['radialLayers']
        lo,hi=meta['ranges'][name]
        require(hi-lo==len(b)*m and m>=3,'Bad control layout')
        ctl=np.concatenate(list(hull33.slabs(a,b)))
        v=a.reshape(-1,3)[ctl]
        solved=mask[lo:hi]==0
        reg=regions[name]={'background':[],'control':[]}
        for layer in (1,2):
            sel=(which==r)&((np.arange(len(edges))<len(one))==(layer==1))
            ids=edges[sel]
            require(len(ids)>0,'Empty native band')
            pts=cc[sel]
            hits=coverage(v,solved,pts)
            record('background',layer,ids,pts,hits)
            reg['background'].append(dict(total=len(ids),zeroNative=int((native[ids]==0).sum()),
                missingSolved=int((hits<0).sum()),unexpectedState=int((mask[ids]!=(1 if layer==1 else 0)).sum())))
        # The last layer is the overset boundary. Test its inward neighbour too.
        idx=np.arange(len(b))*m
        sel=np.r_[idx+m-1,idx+m-2]
        targets=bridge33.centre(v[sel])
        sets[name]=(targets.min(0),targets.max(0),targets,sel+lo)
        hullCells[name]=[]
    idx=0;pp=x.reshape(-1,3)
    for h in hull33.slabs(x,f):
        v=pp[h];lo=v.min(1);hi=v.max(1)
        solved=mask[idx:idx+len(h)]==0
        idx+=len(h)
        for name,(minimum,maximum,_,_) in sets.items():
            keep=solved & ((hi>=minimum)&(lo<=maximum)).all(1)
            if keep.any():hullCells[name].append(h[keep])
    require(idx==count,'Hull ordering changed')
    for name,(_,_,points,ids) in sets.items():
        hits=np.full(len(ids),-1)
        if hullCells[name]:
            hits,_=donor33.locate(pp[np.vstack(hullCells[name])],points)
        for layer,(ix,pts,rows) in enumerate(zip(np.split(hits,2),np.split(points,2),np.split(ids,2)),1):
            record('control',layer,rows,pts,ix)
            regions[name]['control'].append(dict(total=len(rows),missingSolved=int((ix<0).sum()),
                 unexpectedState=int((mask[rows]!=(1 if layer==1 else 0)).sum())))
    complete=all(not r['missingSolved'] and not r['unexpectedState'] and not r.get('zeroNative',0)
                 for region in regions.values() for rows in region.values() for r in rows)
    with (dest/'uncovered34.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['component','side','layer','cell','x_m','y_m','z_m']);w.writerows(failures)
    out=dict(meshSha256=meta['meshSha256'],parts=regions,complete=complete,solverQualified=False,
             scope='Neutral assembly. Final native states and opposing calculated donor counts with independent trilinear containment in calculated cells. Does not certify motion or flux conservation.')
    (dest/'layers34.json').write_text(json.dumps(out,indent=2,allow_nan=False))
    print('LAYERS34',out,flush=True)
    return out

if __name__=='__main__':
    p=Path('vehicle33')
    points,faces,meta=bridge33.read_geometry(p)
    require(focus33.digest(p/'constant/polyMesh')==meta['meshSha256'],'Changed mesh')
    table=trace34.blocks(points,faces,meta)
    mask=np.fromfile(p/'native33.mask',dtype=np.uint8)
    result=audit(table,meta,mask,np.load(p/'native33.stages.npz'),p)
    require(result['complete'],'No continuous two-layer solved overlap')

