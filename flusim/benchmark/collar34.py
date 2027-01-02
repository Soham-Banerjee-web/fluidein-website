"""Body-fitted overset collar extension and near-wall fit for the survey benchmark."""
from pathlib import Path
import json
import numpy as np
from scipy.sparse import csr_matrix
import elevator34,mesh33,hull33,bridge33,trace34,donor33,surface20
from gate32 import read,require

def unit(a):
    return a/np.maximum(np.linalg.norm(a,axis=-1,keepdims=True),1e-16)

def adjacency(f):
    a=f.ravel();b=np.roll(f,1,axis=1).ravel()
    m=csr_matrix((np.ones(len(a)),(a,b)),shape=(int(a.max())+1,)*2)
    return m.multiply(1./m.sum(1)).tocsr()

def normals(x,f):
    q=x[f]
    nn=unit(np.cross(q[:,2]-q[:,0],q[:,3]-q[:,1]))
    a=np.zeros_like(x)
    for i in range(4):np.add.at(a,f[:,i],nn)
    return unit(a)

def clearance(p):
    return np.hypot(p[...,1],p[...,2])-.16*np.sqrt(np.maximum(1-(np.minimum(p[...,0]+.29,0.)/.86)**2,0.))

def window(x):
    t=np.clip(x,0.,1.)
    return t*t*(3.-2*t)

def grow(name,x,f,layers=11,total=.084,relax=.32,slope=1.25,limit=.001,envelope=None):
    M=adjacency(f)
    w=x[:,0];start=x[:,-1];a=start
    radial=unit(start-w)
    old=np.linalg.norm(start-w,axis=1)
    inner=unit(start-x[:,-2])
    maxstep=total-old
    out=[]
    for k in range(layers):
        n=normals(a,f)
        for _ in range(2):n=unit(n+M@n)
        d=unit(.65*n+.15*radial+.20*inner)
        available=(clearance(a)-limit) if envelope is None else envelope(a)-limit
        step=np.minimum(maxstep/layers,available*slope/(layers-k))
        b=a+d*step[:,None]
        lap=M@b-b
        delta=lap-d*(lap*d).sum(1)[:,None]
        b+=relax*delta
        out.append(b)
        a=b
    return np.concatenate([x,np.stack(out,axis=1)],axis=1)

def redistribute(x,curve=1.18,minstep=.0016):
    """Reparameterise thin columns without moving the inner or outer wall."""
    cum=np.c_[np.zeros(len(x)),np.linalg.norm(np.diff(x,axis=1),axis=2).cumsum(1)]
    n=x.shape[1]-1
    q=np.linspace(0,1,n+1)
    # Reduce anisotropy by compressing the near-wall growth in narrow clearances.
    s=(1.-np.minimum(1.,cum[:,-1]/(n*minstep)))[:,None]
    weight=(1.-s)*q[None,:]**curve+s*q[None,:]
    target=weight*cum[:,[-1]]
    col=np.arange(len(x))
    y=x.copy()
    for j in range(1,n):
        t=target[:,j]
        i=(cum<=t[:,None]).sum(1)-1
        a=(t-cum[col,i])/(cum[col,i+1]-cum[col,i])
        y[:,j]=x[col,i]+a[:,None]*(x[col,i+1]-x[col,i])
    return y

def respace(x,midpoint,lower=0.001,relax=.25):
    n=x.shape[1]-1
    u=redistribute(x,1.15)
    # Move only columns whose final step is much smaller than the first.
    h=np.linalg.norm(x[:,midpoint]-x[:,0],axis=1)
    a=np.linalg.norm(x[:,-1]-x[:,midpoint],axis=1)
    ratio=a/h
    weight=window((1.4-ratio)/1.25)
    if lower:weight=np.maximum(weight,window(1.-a/(lower*(n-midpoint))))
    y=x+(u-x)*weight[:,None,None]
    return y

# Extra layers, target reach in open water, tangential smoothing, hull stand-off [m].
PLANS={'part_rudder':(9,.078,.36,.0018),
       'part_elevator':(11,.075,.45,.006),
       'part_aileron_port':(10,.068,.28,.0033),
       'part_aileron_starboard':(10,.068,.28,.0033)}

def envelope(source,name,angles=(-5.,0.,5.)):
    from scipy.spatial.transform import Rotation
    h=read(source/'condition.json')['hinges'][name]
    p=np.asarray(h['pivot'])
    axis=np.asarray(h['axis'])
    require(p.shape==(3,) and np.isfinite(p).all() and abs(np.linalg.norm(axis)-1)<1.e-10,'Invalid hinge')
    rotations=[Rotation.from_rotvec(axis*np.deg2rad(a)) for a in angles]
    return lambda v:np.min([clearance(r.apply(v-p)+p) for r in rotations],axis=0)

def check_sweep(source,name,x):
    from scipy.spatial.transform import Rotation
    h=read(source/'condition.json')['hinges'][name]
    p=np.array(h['pivot'])
    pts,tris,_=surface20.read(source/'constant/triSurface/hull.stl')
    tri=np.array(pts)[np.array(tris)]
    out={}
    for theta in [-5.,-2.5,0.,2.5,5.]:
        r=Rotation.from_rotvec(np.asarray(h['axis'])*np.deg2rad(theta))
        v=r.apply(x[:,-1]-p)+p
        d=np.linalg.norm(v,axis=1)-np.linalg.norm(hull33.project(tri,v),axis=1)
        out[str(theta)]=dict(minRadialMarginM=float(d.min()),intrusions=int((d<=0.).sum()))
    require(not any(s['intrusions'] for s in out.values()),'Rigid pose fringe crosses source hull')
    return out

def geometry(source,name,x,f):
    require(name in PLANS and x.shape[1]==11,'Unsupported source block')
    details={}
    if name=='part_elevator':
        x,details['wallFit']=elevator34.fit(source,x,f)
    nl,target,relax,limit=PLANS[name]
    limit_motion=envelope(source,name) if name=='part_elevator' else None
    y=respace(grow(name,x,f,nl,target,relax,1.,limit,limit_motion),10)
    details['rigidFringeSweep']=check_sweep(source,name,y)
    require(np.array_equal(y[:,0],x[:,0]) and np.isfinite(y).all(),'Wall changed')
    details.update(extraLayers=nl,reachM=target,requestedStandOffM=limit,relaxation=relax)
    return y,details

def optimise(case,name,x,f):
    import opt31,conforming20
    cells=np.concatenate(list(hull33.slabs(x,f)))
    nr=x.shape[1]-1
    wall=f[:,::-1]*(nr+1);outer=f*(nr+1)+nr
    elem=[(5,100,v+1) for v in cells]+[(3,4,v+1) for v in wall]+[(3,3,v+1) for v in outer]
    names={1:(2,'inlet'),2:(2,'outlet'),3:(2,'farField'),4:(2,name),100:(3,'fluid')}
    conforming20.msh(case/'alternative.msh',dict(enumerate(x.reshape(-1,3),1)),elem,names)
    opt31.optimize(case,name,False,quality33=True)
    v,e=opt31.read(case);y=v.reshape(x.shape)
    require(np.array_equal(y[:,[0,-1]],x[:,[0,-1]]),'Optimiser moved a fitted wall or fringe')
    return y,read(case/'optimization31.json')

def audit(source,name,x,f,plan):
    import gap29
    cells=np.concatenate(list(hull33.slabs(x,f)))
    p=x.reshape(-1,3)
    q=gap29.audit(dict(enumerate(p,1)),[(5,100,v+1) for v in cells])
    require(not q['invalid'],'Invalid '+name+' cell')
    a,t,_=surface20.read(source/'constant/triSurface/hull.stl')
    v=hull33.project(np.asarray(a)[np.asarray(t)],p)
    clear=float(np.min(np.linalg.norm(p,axis=1)-np.linalg.norm(v,axis=1)))
    require(clear>0,'Penetration of source hull')
    wall=x[f,0]
    normal=unit(np.cross(wall[:,2]-wall[:,0],wall[:,3]-wall[:,1]))
    h=(normal*(x[f,1]-wall).mean(1)).sum(-1)
    require(h.min()>0,'Non-positive wall spacing')
    quant=np.quantile(h,[0,.05,.5,.95,1])
    return dict(cells=len(cells),radialLayers=x.shape[1]-1,wallFaces=len(f),audit=q,minRadialClearanceM=clear,
                firstNormalMm=(quant*1e3).tolist(),estimatedYPlus=(quant*.5*plan['frictionVelocity']/plan['nu']).tolist())

def build(root,source):
    import focus33
    p,faces,meta=bridge33.read_geometry(root)
    m=read(source/'condition.json')
    require(focus33.digest(root/'constant/polyMesh')==meta['meshSha256'] and meta['archiveSha256']==m['archiveSha256'] and
            meta['nativeMeshOK'] and meta['design']=='standard' and meta['condition']==m['condition'],'Mismatched benchmark')
    blocks=trace34.blocks(p,faces,meta)
    plan=m['mesh']['wallPlan13']
    x,f,info=hull33.generate(source,24,72,1.,(.35,.60),60*plan['nu']/plan['frictionVelocity'])
    info['estimatedYPlus']=(np.asarray(info['firstNormalMm'])*.0005*plan['frictionVelocity']/plan['nu']).tolist()
    blocks['hull']=(x,f,info)
    for name in mesh33.PARTS[1:]:
        a,b,_=blocks[name]
        y,d=geometry(source,name,a,b)
        if name in ('part_rudder','part_elevator'):
            import standOff34
            y,d['baseOptimisation']=optimise(source,name,y,b)
            y,d['hullEnvelope']=standOff34.refit(name,y,b,(x,f),adjacency(b))
            y,d['optimisation']=optimise(source,name,y,b)
            # Interior smoothing changes the footprint of an outer cell even
            # when the fringe vertices are pinned. Restore clearance on the
            # final grid before qualification, then recheck metric quality.
            sign=1 if name=='part_rudder' else -1
            env=standOff34.hull_envelope(x,f,sign)
            left,_=standOff34.deficits(y,b,sign,env,0.)
            record=d['hullEnvelope']
            record['afterOptimisationConflicts']=len(left)
            record['affectedLocalCells']=left.tolist()
            if len(left):
                y,record['finalRepair']=standOff34.refit(name,y,b,(x,f),adjacency(b))
                left,_=standOff34.deficits(y,b,sign,env,0.)
            record['remainingConflicts']=len(left)
            require(not len(left),'Post-optimisation root envelope failed')
            d['rigidFringeSweep']=check_sweep(source,name,y)
            print('STANDOFF34',name,d['hullEnvelope'],flush=True)
        d.update(audit(source,name,y,b,plan))
        print('COLLAR34',name,d,flush=True)
        blocks[name]=(y,b,d)
    regions={k:v[2] for k,v in blocks.items()}
    np.savez_compressed(root/'native33.collars.npz',**{k:t[0] for k,t in blocks.items() if k!='hull'})
    n=sum(v['cells'] for v in regions.values())
    require(n<=min(m['mesh']['cellLimit'],4800000),'Budget exceeded')
    candidate=donor33.assess(blocks)
    print('FORWARD34',candidate,flush=True)
    require(candidate['complete'],'Fringe not covered')
    q=mesh33.native(root,blocks)
    require(q['cells']==n,'Count mismatch')
    q.update(regions=regions,design='collars34',archiveSha256=m['archiveSha256'],condition=m['condition'],
             cellLimit=m['mesh']['cellLimit'],baseMeshSha256=meta['meshSha256'],meshSha256=focus33.digest(root/'constant/polyMesh'),
             nativeMeshOK=False,solverQualified=False,overlap=candidate,scope='Survey benchmark, neutral static mesh commissioning only')
    (root/'assembly33.json').write_text(json.dumps(q,indent=2,allow_nan=False))
    print('BUILD34',n,q['meshSha256'],flush=True)

if __name__=='__main__':build(Path('vehicle33'),Path('sweepCase'))
