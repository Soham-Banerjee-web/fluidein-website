"""Cheap finite-volume proxy diagnostics, not replacement for OpenFOAM."""
import numpy as np

def evaluate(points,tets):
    ids=sorted(points);idx={v:i for i,v in enumerate(ids)}
    p=np.asarray([points[v] for v in ids],float);t=np.asarray([[idx[v] for v in a] for a in tets],np.int64)
    cell=p[t];cent=cell.mean(1)
    vol=np.abs(np.einsum('ij,ij->i',np.cross(cell[:,1]-cell[:,0],cell[:,2]-cell[:,0]),cell[:,3]-cell[:,0]))/6
    f=np.concatenate([np.delete(t,i,axis=1) for i in range(4)],axis=0);f.sort(axis=1)
    owner=np.tile(np.arange(len(t)),4)
    order=np.lexsort((f[:,2],f[:,1],f[:,0]));f=f[order];owner=owner[order]
    same=np.all(f[1:]==f[:-1],axis=1);ix=np.flatnonzero(same)
    if len(ix) and np.any(np.diff(ix)==1):raise ValueError('Non-manifold internal faces in FV audit')
    fc=p[f[ix]].mean(1);j=owner[ix];k=owner[ix+1]
    n=np.cross(p[f[ix,1]]-p[f[ix,0]],p[f[ix,2]]-p[f[ix,0]])
    d=cent[k]-cent[j];area=np.linalg.norm(n,axis=1)
    unit=n/np.maximum(area[:,None],1e-100)
    cosine=np.abs(np.einsum('ij,ij->i',unit,d))/np.maximum(np.linalg.norm(d,axis=1),1e-100)
    angle=np.degrees(np.arccos(np.clip(cosine,0,1)))
    da=np.abs(np.einsum('ij,ij->i',unit,fc-cent[j]));db=np.abs(np.einsum('ij,ij->i',unit,fc-cent[k]))
    w=np.minimum(da,db)/np.maximum(da+db,1e-100)
    ratio=np.minimum(vol[j],vol[k])/np.maximum(np.maximum(vol[j],vol[k]),1e-100)
    # Area-weighted tensor proxy using internal faces only, scaled to
    # one for a regular internal cube. Authoritative check remains OpenFOAM.
    tensor=np.zeros((len(t),3,3));areas=np.zeros(len(t))
    outer=unit[:,:,None]*unit[:,None,:]*(area*.5)[:,None,None]
    for k0 in (j,k):
        np.add.at(tensor,k0,outer);np.add.at(areas,k0,area*.5)
    det_legacy=27*np.linalg.det(tensor/np.maximum(areas[:,None,None],1e-100))
    # Include the area of uncoupled boundary faces in normalization as a
    # conservative alternative; calibrate against native cellDeterminant.
    all_area=np.linalg.norm(np.cross(p[f[:,1]]-p[f[:,0]],p[f[:,2]]-p[f[:,0]]),axis=1)*.5
    total=np.zeros(len(t));np.add.at(total,owner,all_area)
    det_boundary=27*np.linalg.det(tensor/np.maximum(total[:,None,None],1e-100))
    # OpenCFD primitiveMeshTools 2312 full-3D determinant formulation.
    squared=n[:,:,None]*n[:,None,:]*.25; st=np.zeros_like(tensor);nf=np.zeros(len(t))
    for k0 in (j,k):
        np.add.at(st,k0,squared);np.add.at(nf,k0,1)
    avg=areas/np.maximum(nf,1)
    det_ref=np.abs(np.linalg.det(st/np.maximum(avg[:,None,None]**2,1e-100)))/8
    det=np.minimum(det_ref,det_boundary)
    return dict(cells=len(t),internalFaces=len(ix),maxNonOrthogonality=float(angle.max()) if len(angle) else None,
        facesAbove65=int((angle>65).sum()),facesAbove70=int((angle>70).sum()),lowInterpolationWeight=int((w<.05).sum()),
        lowVolumeRatio=int((ratio<.01).sum()),lowDeterminantProxy=int((det<.001).sum()),minDeterminantProxy=float(det.min()),legacyLowDeterminantProxy=int((det_legacy<.001).sum()),boundaryNormalizedLowDeterminantProxy=int((det_boundary<.001).sum()),sourceBasedLowDeterminantProxy=int((det_ref<.001).sum()),scope='tetra core centroid-based proxy; authoritative OpenFOAM check still required')
