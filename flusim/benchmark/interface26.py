"""Audit unexpected segment Steiner nodes; propagate exact edge splits through all prism columns."""
from collections import defaultdict
import numpy as np
import surface20 as s
def reconcile(points,tets,boundary,original,facets,shells,rows):
    # Existing vertex numbering is separately guarded; no approximate welding.
    for i,x in enumerate(original,1):
        if i not in points or s.norm(s.sub(x,points[i]))>1e-10:raise ValueError('Original locked node moved or renumbered')
    actual=defaultdict(list)
    for f,m in boundary:
        if m>=4:actual[m].append(tuple(f))
    result={};new_original=[];new_facets=[];mapping={};detail=[]
    minoff=min(x[1] for x in shells.values());new_original.extend(original[:minoff])
    mapping.update({i:i for i in range(1,minoff+1)})
    new_facets.extend((f,m) for f,m in facets if m<4)
    for name,(marker,off,p,f,n,h,cols) in shells.items():
        if cols is None:raise ValueError('Missing locked prism columns')
        local={off+i+1:i for i in range(len(p))};ids=list(local);F=list(f);C=np.asarray(cols,float)
        added=sorted({i for face in actual[marker] for i in face}-set(local))
        for node in added:
            # Identify an edge of the currently declared shell by geometric interpolation.
            e=np.array(sorted({tuple(sorted((a,b))) for face in F for a,b in zip(face,face[1:]+face[:1])}),int)
            a,b=C[-1,e[:,0]],C[-1,e[:,1]];d=b-a
            t=np.einsum('ij,ij->i',np.asarray(points[node])-a,d)/np.einsum('ij,ij->i',d,d)
            err=np.linalg.norm(a+t[:,None]*d-points[node],axis=1)
            hit=np.flatnonzero((err<=1e-10)&(t>1e-7)&(t<1-1e-7))
            if len(hit)!=1:raise ValueError('Steiner point not uniquely on a locked edge')
            j=hit[0];u,v=map(int,e[j]);lam=float(t[j]);k=len(ids)
            # All layers split by identical fraction, preserving physical triangles exactly.
            col=C[:,u]*(1-lam)+C[:,v]*lam;col[-1]=points[node]
            C=np.concatenate([C,col[:,None,:]],axis=1);local[node]=k;ids.append(node)
            out=[];split=0
            for face in F:
                if u in face and v in face:
                    for z in range(3):
                        A,B,D=face[z],face[(z+1)%3],face[(z+2)%3]
                        if {A,B}=={u,v}:out.extend([(A,k,D),(k,B,D)]);split+=1;break
                else:out.append(face)
            if split!=2:raise ValueError('Locked edge is not a two-face manifold')
            F=out;detail.append(dict(patch=name,node=node,edge=[ids[u],ids[v]],fraction=lam,offsetErrorM=float(err[j])))
        expected={tuple(sorted(ids[i] for i in face)) for face in F};observed={tuple(sorted(face)) for face in actual[marker]}
        if expected!=observed or len(expected)!=len(actual[marker]):raise ValueError('Unexplained locked-facet change')
        # Check signed volumes of every propagated prism partition before accepting.
        ff=np.asarray(F,int)
        for layer in range(len(C)-1):
            A,B,D,E,G,H=np.concatenate([C[layer,ff],C[layer+1,ff]],axis=1).transpose(1,0,2)
            def v(a,b,c,d):return np.einsum('ij,ij->i',np.cross(b-a,c-a),d-a)/6
            if min(v(A,B,D,E).min(),v(B,D,E,G).min(),v(D,E,G,H).min())<=1e-20:raise ValueError('Propagated prism split creates invalid volume')
        offset=len(new_original);new_original.extend(map(tuple,C[-1]))
        mapping.update({node:offset+i+1 for i,node in enumerate(ids)})
        new_facets.extend((tuple(offset+i for i in face),marker) for face in F)
        norms=[]
        for i in range(len(ids)):
            u=C[1,i]-C[0,i];norms.append(tuple(u/np.linalg.norm(u)))
        result[name]=(marker,offset,list(map(tuple,C[0])),F,norms,h,C.tolist());rows[name]['faces']=len(F)
        projection=[]
        for face in F:
            a,b,c=(C[0,i] for i in face);norm=s.unit(s.cross(s.sub(b,a),s.sub(c,a)))
            projection.append(sum(s.dot(norm,norms[i]) for i in face)/3)
        rows[name].update(projectedCoverageFraction=sum(v>=.15 for v in projection)/len(projection),projectedMinFirstLayerM=rows[name]['firstLayerM']*min(projection),projectedMeanStackM=rows[name]['stackM']*sum(projection)/len(projection))
    for i in sorted(points):
        if i not in mapping:mapping[i]=len(mapping)+1
    if len(set(mapping.values()))!=len(points):raise ValueError('Nonbijective renumbering')
    pp={mapping[i]:v for i,v in points.items()};tt=[tuple(mapping[i] for i in t) for t in tets];bb=[(tuple(mapping[i] for i in f),m) for f,m in boundary]
    return pp,tt,bb,new_original,new_facets,result,dict(propagatedSteinerNodes=detail,exactRefinedInterface=True,geometryMoved=False,farfieldExtraNodes=len({i for f,m in boundary if 0<m<4 for i in f if i>len(original)}))
