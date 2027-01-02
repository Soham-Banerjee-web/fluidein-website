"""Isolate each appendage on exactly the focused hull at rest. Diagnostic only."""
from pathlib import Path
import json,sys,re
import numpy as np
import mesh33,stencil33,bridge33,focus33
from gate32 import read,require

def prepare(root):
    points,faces,q=bridge33.read_geometry(root)
    require(q['design'] in ('focused','collars34') and q['nativeMeshOK'] and q['overlap']['complete']
            and q['meshSha256']==focus33.digest(root/'constant/polyMesh'),'Wrong focused grid')
    def block(name):
        g=q['regions'][name]
        wall=faces[name][:,::-1]
        ids,inv=np.unique(wall,return_inverse=True)
        cols=points[ids[:,None]+np.arange(g['radialLayers']+1)]
        require(4*g['wallFaces']==len(inv.ravel()),'Missing columns')
        return cols,inv.reshape(-1,4),g
    hull=block('hull')
    for name in mesh33.PARTS[1:]:
        p=root/'pairs'/name
        blocks={'hull':hull,name:block(name)}
        info=mesh33.native(p,blocks,pair=name)
        require(info['cells']==sum(b[2]['cells'] for b in blocks.values()),'Pair count mismatch')
        coverage=q['overlap']['surfaces'][name]
        info.update(regions={k:b[2] for k,b in blocks.items()},design='isolated-pair',
                    parentMeshSha256=q['meshSha256'],meshSha256=focus33.digest(p/'constant/polyMesh'),
                    nativeMeshOK=False,solverQualified=False,overlap={'complete':coverage['missing']==0,'surface':coverage})
        (p/'assembly33.json').write_text(json.dumps(info,indent=2,allow_nan=False))
        print('PAIRS33 prepared',name,info['cells'],flush=True)

def stages(p,q):
    # Diagnostic time index 1 is used only to enable native debug writes.
    # All coordinates stay fixed. No transport equations are constructed.
    count=q['cells'];bg=q['regions']['hull'];n=bg['cells'];layers=bg['radialLayers']
    stats={};snapshots={}
    for tag in ('allCellTypes_patch','allCellTypes_hole','allStencil_hole','allCellTypes_walk','allCellTypes'):
        file=p/'1'/tag
        if not file.is_file():continue
        data=file.read_bytes()
        m=re.search(rb'internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s+\(\s*',data)
        if not m:continue
        v=np.fromstring(data[m.end():].split(b')',1)[0],sep=' ')
        require(int(m[1])==len(v)==count and np.isfinite(v).all(),'Truncated stage '+tag)
        a=v[:n].astype(np.int32).reshape(-1,layers)
        snapshots[tag]=a
        def hist(w):return {str(int(x)):int(y) for x,y in zip(*np.unique(w,return_counts=True))}
        stats[tag]={'background':hist(a),'farField':hist(a[:,-1]),'hullWall':hist(a[:,0])}
    if snapshots:np.savez_compressed(p/'native33.stages.npz',**snapshots)
    return stats

def review(root):
    q=read(root/'assembly33.json')
    rows={}
    for name in mesh33.PARTS[1:]:
        p=root/'pairs'/name
        row=rows[name]={'passed':False}
        try:
            info=read(p/'assembly33.json')
            require(info['parentMeshSha256']==q['meshSha256'],'Wrong pair parent')
            require((p/'status').read_text().strip()=='0','Native probe failed')
            mesh33.review(p,pair=name)
            row['stages']=stages(p,info)
            stencil33.probe(p,pair=name)
            if q['design']=='collars34':
                import trace34,proof34,layers34
                table=trace34.blocks(*bridge33.read_geometry(p),pair=name)
                mask=np.fromfile(p/'native33.mask',dtype=np.uint8)
                n=info['regions']['hull']['cells']
                x,f,_=table['hull']
                snapshots=np.load(p/'native33.stages.npz')
                tr=trace34.trace(x,f,{name:table[name]},snapshots,mask[:n],p)
                row['trace']=tr
                hits=proof34.lookup(np.loadtxt(p/'native33.coverage',dtype=np.int64,ndmin=2),mask)
                states=dict(allCellTypes_hole=mask[:n],allStencil_hole=(hits[:n]>=0).astype(np.int32))
                row['active']=layers34.audit(table,info,mask,states,p,pair=name)
                row['nativeCoverage']=proof34.proof(table,info,mask,hits,p,pair=name)
                require(row['active']['complete'] and row['nativeCoverage']['complete'],'Incomplete pair coverage')
                require(not tr['brokenFaces'] and not tr['parts'][name]['secondWithoutCandidate'],'Unprotected pair front')
            row['passed']=True
        except (OSError,ValueError,KeyError) as err:row['error']=str(err)
        if (p/'stencil33.json').is_file():
            row['native']=read(p/'stencil33.json')
        print('PAIRS33',name,row,flush=True)
    report={'parentMeshSha256':q['meshSha256'],'pairs':rows,'solverQualified':False,
            'scope':'Single control plus hull at rest. Static index 1 only enables trace fields. No flow or motion.'}
    (root/'pairs33.json').write_text(json.dumps(report,indent=2,allow_nan=False))
    require(all(r['passed'] for r in rows.values()),'At least one isolated interface failed')
if __name__=='__main__':
    {'prepare':prepare,'review':review}[sys.argv[1]](Path('vehicle33'))
