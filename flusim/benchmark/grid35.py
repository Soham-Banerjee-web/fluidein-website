"""Trim only the remote ends of the focused hull, retaining native cell IDs."""
from pathlib import Path
import hashlib,json
import numpy as np
from gate32 import read,require
import hull33,mesh33
from overset31 import write,seq

R,E,P,S=mesh33.PARTS[1:]
SETS={'rudder':(R,), 'elevator':(E,), 'port':(P,), 'starboard':(S,), 'aileron':(P,S),'combined':(R,E,P,S),'reversal':(R,E,P,S)}
def load(path):
    q=read(path/'mesh.json')
    data=path/'blocks.npz'
    require(q['meshSha256']==read(Path('evidence34.json'))['neutral']['mesh']['meshSha256']
            and q['nativeMeshOK'] and hashlib.sha256(data.read_bytes()).hexdigest()==q['blocksSha256'],
            'Inconsistent frozen mesh')
    with np.load(data,allow_pickle=False) as z:
        blocks={k:(z[k],z[k+'_faces']) for k in mesh33.PARTS}
    return q,blocks

def trim(block,q,kind):
    x,f=block
    h=q['regions']['hull'];nr=46
    v,g=hull33.ring_grid(h['panels'],h['axialIntervals'])
    require(np.array_equal(f,g) and x.shape[1]==73,'Unexpected hull topology')
    # Keep the O-grid on the control-bearing section. Front and rear caps
    # are excluded. Rudder and elevator each use one half of the annulus.
    low,high={'rudder':(14,110),'elevator':(14,110),'port':(68,150),'starboard':(68,150),'aileron':(68,150)}.get(kind,(14,150))
    iv=v[f,0];mid=iv.mean(1);z=v[f,2].mean(1)
    use=(mid>low)&(mid<high)
    if kind=='rudder':use &= z>=h['panels']*.5
    if kind=='elevator':use &= z<=h['panels']*.5
    if kind=='port':use &= v[f,1].mean(1)>=h['panels']*.5
    if kind=='starboard':use &= v[f,1].mean(1)<=h['panels']*.5
    columns=np.flatnonzero(use)
    ids,inv=np.unique(f[use],return_inverse=True)
    sub=inv.reshape(-1,4).astype(np.int32)
    bgids=(columns[:,None]*h['radialLayers']+np.arange(nr)).ravel()
    return x[ids,:nr+1].copy(),sub,bgids,(v[ids,0],low,high)

def open_topology(f,nr,limits):
    # Pair all interior edges once. Exposed edges become actual physical
    # boundaries. The radial cell order is unchanged from the sealed parent.
    axial,low,high=limits
    edge=np.stack([f,np.roll(f,-1,axis=1)],axis=-1).reshape(-1,2)
    a,b=np.sort(edge.astype(np.int64),axis=1).T
    key=a*(int(f.max())+1)+b
    order=np.argsort(key,kind='stable')
    _,start,count=np.unique(key[order],return_index=True,return_counts=True)
    require((count<=2).all() and (a<b).all(),'Nonmanifold edge')
    l=order[start[count==2]];r=order[start[count==2]+1]
    require(np.array_equal(edge[l],edge[r,::-1]) and (l//4<r//4).all(),'Unpaired faces')
    k=np.arange(nr,dtype=np.int32)
    def sides(index):
        e=edge[index,None,:]*(nr+1)+k[None,:,None]
        return np.concatenate([e,e[:,:,::-1]+1],axis=2).reshape(-1,4)
    def cells(index):return ((index//4).astype(np.int32)[:,None]*nr+k).ravel()
    radial=f[:,None,:]*(nr+1)+k[None,1:,None]
    base=np.arange(len(f),dtype=np.int32)*nr
    own=(base[:,None]+k[:-1]).ravel()
    owner=np.r_[cells(l),own];nei=np.r_[cells(r),own+1]
    faces=np.vstack([sides(l),radial.reshape(-1,4)])
    ix=np.lexsort((nei,owner))
    exposed=order[start[count==1]]
    j=axial[edge[exposed]]
    into=(j==high).all(1);out=(j==low).all(1)
    tags={'hull':[(f[:,::-1]*(nr+1),base)],'outer':[(f*(nr+1)+nr,base+nr-1)]}
    for tag,flag in [('inlet',into),('outlet',out),('outer',~(into|out))]:
        if flag.any():tags.setdefault(tag,[]).append((sides(exposed[flag]),cells(exposed[flag])))
    return (faces[ix],owner[ix],nei[ix]),tags

def make(root,kind,source=Path('frozen35'),bias=None):
    q,blocks=load(source)
    chosen=SETS[kind]
    x,f,globalbg,limits=trim(blocks['hull'],q,kind)
    inner,patches=open_topology(f,x.shape[1]-1,limits)
    internal=[inner];pts=[x.reshape(-1,3)];num=len(globalbg)
    point=len(pts[0]);parents=[globalbg];patches['fringe']=[]
    ranges={'hull':[0,num]};markers={};zones=[]
    for name in chosen:
        y,g=blocks[name];nr=y.shape[1]-1
        neutral=y
        if bias:
            from scipy.spatial.transform import Rotation
            hinge=q['condition35']['hinges'][name]
            axis=np.asarray(hinge['axis']);origin=np.asarray(hinge['pivot'])
            require(abs(np.linalg.norm(axis)-1)<1e-10 and abs(bias[name])==5,'Unsupported pre-rotation')
            rot=Rotation.from_rotvec(axis*np.deg2rad(bias[name]))
            y=rot.apply((neutral-origin).reshape(-1,3)).reshape(neutral.shape)+origin
        n=len(g)*nr
        internalRows,wall,fringe=mesh33.topology(g,nr,point,num)
        internal.append(internalRows);patches[name]=[wall];patches['fringe'].append(fringe)
        zones.append(name+'Zone { type cellZone; cellLabels List<label> '+seq(range(num,num+n))+'; }')
        p=y.reshape(-1,3);pts.append(p)
        h=q['condition35']['hinges'][name]
        rel=p-np.array(h['pivot'])
        j=int(np.argmax(np.linalg.norm(np.cross(rel,h['axis']),axis=1)))
        markers[name]=dict(point=point+j,neutral=neutral.reshape(-1,3)[j].tolist(),**h)
        ranges[name]=[num,num+n];a,b=q['ranges'][name]
        require(n==b-a,'Changed collar size')
        parents.append(np.arange(a,b,dtype=np.int32))
        num+=n;point+=len(p)
    path=root/'constant/polyMesh';path.mkdir(parents=True,exist_ok=True)
    faces,owner,nei=map(list,zip(*internal));ni=sum(map(len,nei));offset=ni;bounds=[]
    tags=('fringe','hull',*chosen,'inlet','outlet','outer')
    for tag in tags:
        rows=patches[tag]
        size=sum(len(v) for v,_ in rows)
        typ='overset' if tag=='fringe' else 'wall' if tag in mesh33.PARTS else 'patch'
        bounds.append(f'{tag} {{ type {typ}; nFaces {size}; startFace {offset}; }}')
        offset+=size
        for v,o in rows:faces.append(v);owner.append(o)
    require(ni+offset==6*num,'Incorrect face incidence')
    for label,cls,data,fmt in [('points','vectorField',pts,'(%.17g %.17g %.17g)'),('faces','faceList',faces,'4(%d %d %d %d)'),('owner','labelList',owner,'%d'),('neighbour','labelList',nei,'%d')]:
        with (path/label).open('w',newline='\n') as out:
            out.write('FoamFile\n{ version 2.0; format ascii; class '+cls+'; object '+label+'; }\n'+str(sum(map(len,data)))+'\n(\n')
            for arr in data:np.savetxt(out,arr,fmt=fmt)
            out.write(')\n')
    write(path/'boundary',seq(bounds),'polyBoundaryMesh')
    write(path/'cellZones',seq(zones),'regIOobject')
    np.savez_compressed(root/'parent35.npz',ids=np.concatenate(parents).astype(np.int32))
    (root/'probes35').write_text(''.join(f"{i} {d['point']}\n" for i,d in enumerate(markers.values(),1)))
    import focus33
    m=dict(cells=num,ranges=ranges,tags=tags,markers=markers,kind=kind,speed=q['condition35']['condition']['speed'],
           parent=q['meshSha256'],digest=focus33.digest(path),**q['job35'],solverQualified=False,
           scope='Truncated hull commissioning domain with unchanged parent control collars. No production AUV loads.')
    return m
