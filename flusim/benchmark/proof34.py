"""Independent native point-in-cell proof for the two final overlap layers."""
import numpy as np
from gate32 import require
import trace34,mesh33

def lookup(rows,mask):
    require(rows.ndim==2 and rows.shape[1]==2 and len(rows)>0,'Missing native cell queries')
    ids,donors=rows.T
    require(len(np.unique(ids))==len(ids) and ids.min()>=0 and ids.max()<len(mask)
            and donors.min()>=-1 and donors.max()<len(mask),'Corrupt native coverage')
    data=np.full(len(mask),-2,dtype=np.int32)
    data[ids]=donors
    return data

def proof(table,q,mask,hits,dest=None,pair=None):
    parts=mesh33.PARTS if pair is None else ('hull',pair)
    require((pair is None or pair in mesh33.PARTS[1:]) and set(table)==set(q['ranges'])==set(parts),'Wrong native regions')
    a,f,h=table['hull'];nr=h['radialLayers'];n=h['cells']
    require(len(mask)==q['cells']==len(hits) and q['ranges']['hull']==[0,n],'Invalid mask size')
    cut=mask[:n]==2
    require(cut.any() and not cut.reshape(-1,nr)[:,[0,-1]].any(),'Lost physical boundaries')
    _,_,first,second=trace34.rings(cut,trace34.adj4(f),nr)
    require(len(first)>0 and len(second)>0,'Empty transfer band')
    require(np.array_equal(np.sort(first),np.flatnonzero(mask[:n]==1)),'Unexpected receiver placement')
    part=np.full(len(mask),-1,np.int8)
    for i,name in enumerate(parts):
        start,end=q['ranges'][name];part[start:end]=i
    require(part.min()>=0,'Incomplete native regions')
    failures=[]
    def check(ids,level,side):
        selected=hits[ids]
        require(len(ids) and np.all(selected!=-2),'Missing native overlap evidence')
        bad=selected<0
        good=~bad
        bad[good]=(mask[selected[good]]!=0)|(part[selected[good]]==part[ids[good]])
        if side=='control':bad[good]|=part[selected[good]]!=0
        inactive=mask[ids]!=(1 if level==1 else 0)
        if dest is not None and (bad|inactive).any():
            failed=ids[bad|inactive]
            key=parts[part[failed[0]]]
            local=failed-q['ranges'][key][0]
            xyz=trace34.centres(*table[key][:2],local)
            for ix,p,miss,wrong in zip(failed,xyz,bad[bad|inactive],inactive[bad|inactive]):
                failures.append([key,level,ix,*p,int(mask[ix]),int(hits[ix]),int(miss),int(wrong)])
        return dict(total=len(ids),missingSolved=int(bad.sum()),wrongType=int(inactive.sum()),
                    firstFailureIds=ids[bad|inactive][:10].tolist())
    result={'background':[check(first,1,'background'),check(second,2,'background')]}
    for name in parts[1:]:
        start,end=q['ranges'][name]
        m=table[name][2]['radialLayers']
        result[name]=[check(np.arange(start+m-level,end,m),level,'control') for level in [1,2]]
    if dest is not None:
        import csv
        with (dest/'nativeFailures34.csv').open('w',newline='') as stream:
            w=csv.writer(stream)
            w.writerow(['component','layer','cell','x_m','y_m','z_m','finalType','nativeContainingDonor','missingSolved','wrongType'])
            w.writerows(failures)
    success=all(not (r['missingSolved'] or r['wrongType']) for items in result.values() for r in items)
    return dict(layers=result,complete=success,meshSha256=q['meshSha256'],scope='Native pointInCell with CELL_TETS, on final mesh.C() points, opposing calculated cells only. Static test.')
