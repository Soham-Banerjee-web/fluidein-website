"""Export automatic spatial diagnostics from OpenFOAM VTP evidence."""
import base64,json,re,struct,sys,xml.etree.ElementTree as E
from pathlib import Path
import numpy as np
def readarray(node):
    b=base64.b64decode(node.text); n=struct.unpack('<Q',b[:8])[0]
    if n!=len(b)-8:raise ValueError('Unsupported VTP encoding')
    return np.frombuffer(b[8:],dtype={'Float32':'<f4','Float64':'<f8','Int32':'<i4','Int64':'<i8'}[node.get('type')])
def diagnose(case):
    out={'scope':'exported polygon centroids or points, not individual defective cells','available':False,'sets':{}}
    p=case/'log.checkMesh'
    if not p.exists():
        out['reason']='No checkMesh log; generation/import did not complete'
    else:
        text=p.read_text(errors='replace');m=re.search(r'Overall domain bounding box \(([^)]+)\) \(([^)]+)\)',text)
        out['meshOK']='Mesh OK.' in text
        if m:
            lo,hi=[np.fromstring(x,sep=' ') for x in m.groups()]
            # Normalize by minimum domain span; compare across meshes.
            delta=.3
            for file in case.rglob('*.vtp'):
                if file.stem not in ('cellDeterminant','nonOrthoFaces','shortEdges','highAspectRatioCells','lowWeightFaces','faceVolumeRatio','oneInternalFaceCells','twoInternalFacesCells','skewFaces'):continue
                try:
                    root=E.parse(file);a={x.get('Name'):readarray(x) for x in root.findall('.//DataArray')};pts=a['Points'].reshape(-1,3)
                    if 'offsets' in a:
                        starts=np.r_[0,a['offsets'][:-1]];v=np.add.reduceat(pts[a['connectivity']].astype(float),starts,axis=0)/np.diff(np.r_[0,a['offsets']])[:,None]
                    else:v=pts
                    count=(np.minimum(v-lo,hi-v)<delta).sum(axis=1)
                    out['sets'][file.stem]=dict(samples=len(v),nearOuterBoundary=int((count>=1).sum()),nearOuterEdges=int((count>=2).sum()),nearOuterCorners=int((count>=3).sum()),distanceM=delta)
                except Exception as e:out['sets'][file.stem]={'error':str(e)}
            out['available']=True
    (case/'spatial22.json').write_text(json.dumps(out,indent=2))
if __name__=='__main__':diagnose(Path(sys.argv[1]))
