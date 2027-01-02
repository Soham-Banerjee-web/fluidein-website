import zipfile,xml.etree.ElementTree as ET,base64,struct,json,sys
import numpy as np
z=zipfile.ZipFile(sys.argv[1])
def arr(e):
    q=base64.b64decode(''.join(e.text.split())); n=struct.unpack_from('<Q',q)[0]; assert len(q)==8+n
    return np.frombuffer(q,dtype={'Float32':'<f4','Int32':'<i4','Float64':'<f8','Int64':'<i8'}[e.get('type')],offset=8)
rows={}
for name in z.namelist():
    if not name.endswith('/concaveCells.vtp'): continue
    policy=name.split('/')[1]; stage=name.split('/')[3]
    piece=ET.fromstring(z.read(name)).find('PolyData/Piece')
    p=arr(piece.find('Points/DataArray')).reshape(-1,3)
    poly={e.get('Name'):arr(e) for e in piece.findall('Polys/DataArray')}
    ix=poly['connectivity']; ends=poly['offsets']; start=np.r_[0,ends[:-1]]; count=ends-start
    v=p[ix]; centre=np.add.reduceat(v,start,axis=0)/count[:,None]
    spans=np.maximum.reduceat(v,start,axis=0)-np.minimum.reduceat(v,start,axis=0)
    # A face perpendicular to a Cartesian axis has zero span along that axis.
    aligned=(spans.min(axis=1)<2e-7)
    r=np.hypot(centre[:,1],centre[:,2])
    x=centre[:,0]; masks={'wake_aft_x_below_-1.2':x< -1.2,'body_x_-1.2_to_1.2':(x>=-1.2)&(x<=1.2),'forward_x_above_1.2':x>1.2,'outside_radial_0.4m':r>.4,'rudder_gap_local':(np.abs(x+.836)<.05)&(np.abs(centre[:,1])<.05)&(np.abs(centre[:,2]-.13)<.05)}
    row={'polygons':len(count),'points':len(p),'axis_aligned_pct':100*aligned.mean(),'nonquad_pct':100*(count!=4).mean(),'bounds_m':[p.min(axis=0).tolist(),p.max(axis=0).tolist()],'face_centroid_pct':{k:100*m.mean() for k,m in masks.items()},'polygon_vertices':{str(k):int(v) for k,v in zip(*np.unique(count,return_counts=True))}}
    rows[policy+'/'+stage]=row
    print(policy,stage,json.dumps(row))
print('NOTE: exported polygons, not independent cells; no connectivity to full mesh or cellLevel available.')
with open(sys.argv[2],'w') as f: json.dump(rows,f,indent=2)

