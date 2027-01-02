"""Calibrate geometry proxy against native imported OpenFOAM determinant field/set."""
import json,re,sys
from pathlib import Path
import numpy as np
def body(p):
    s=p.read_text(errors='strict');s=re.sub(r'/\*.*?\*/|//[^\n]*','',s,flags=re.S)
    m=re.search(r'\n\s*(\d+)\s*\(',s)
    if not m:raise ValueError('Missing ASCII list: '+str(p))
    return int(m[1]),s[m.end():s.rfind(')')]
def lists(p,kind):
    n,s=body(p)
    if kind=='points':x=np.array([list(map(float,v.split())) for v in re.findall(r'\(([^()]*)\)',s)])
    elif kind=='faces':x=[list(map(int,v.split())) for v in re.findall(r'\d+\s*\(([^()]*)\)',s)]
    else:x=np.fromstring(s,sep=' ',dtype=np.int64)
    if len(x)!=n:raise ValueError('Incorrect list length '+str(p))
    return x
def evaluate(points,faces,owner,neighbour,coupled):
    n=int(max(owner.max(),neighbour.max() if len(neighbour) else 0))+1
    a=np.array([np.cross(points[f],np.roll(points[f],-1,axis=0)).sum(axis=0)*.5 for f in faces])
    mag=np.linalg.norm(a,axis=1)
    if np.any(mag<=0):raise ValueError('Zero face area')
    outer=a[:,:,None]*a[:,None,:]/mag[:,None,None]
    allsum=np.zeros(n);insum=np.zeros(n);tensor=np.zeros((n,3,3));alltensor=np.zeros_like(tensor)
    internal=np.arange(len(faces))<len(neighbour);internal|=coupled
    np.add.at(allsum,owner,mag);np.add.at(alltensor,owner,outer)
    np.add.at(allsum,neighbour,mag[:len(neighbour)]);np.add.at(alltensor,neighbour,outer[:len(neighbour)])
    np.add.at(insum,owner[internal],mag[internal]);np.add.at(tensor,owner[internal],outer[internal])
    np.add.at(insum,neighbour,mag[:len(neighbour)]);np.add.at(tensor,neighbour,outer[:len(neighbour)])
    def calc(t,s):return 27*np.linalg.det(t/np.maximum(s[:,None,None],1e-100))
    # OpenCFD primitiveMeshTools 2312, full 3D: squared area vectors
    # normalized by mean coupled/internal face area, cube determinant / 8.
    squared=a[:,:,None]*a[:,None,:]
    st=np.zeros_like(tensor);nf=np.zeros(n)
    np.add.at(st,owner[internal],squared[internal]);np.add.at(nf,owner[internal],1)
    np.add.at(st,neighbour,squared[:len(neighbour)]);np.add.at(nf,neighbour,1)
    avg=insum/np.maximum(nf,1)
    of=np.abs(np.linalg.det(st/np.maximum(avg[:,None,None]**2,1e-100)))/8
    return {'legacyInternal':calc(tensor,insum),'allFaceDenominator':calc(tensor,allsum),'allFaces':calc(alltensor,allsum),'openCFD2312SquaredArea':of}
def audit(case):
    mesh=case/'constant/polyMesh';log=case/'log.checkMesh'
    out={'nativeCheckCompleted':False,'scope':'calibration only; never replaces checkMesh'}
    if not log.exists():return dict(out,reason='No checkMesh log')
    txt=log.read_text(errors='replace');out['nativeCheckCompleted']='End' in txt and ('Mesh OK.' in txt or bool(re.search(r'Failed \d+ mesh checks?',txt)))
    hit=re.search(r'Cells with small determinant[^\n]*number of cells:\s*(\d+)',txt,re.I)
    out['nativeCountFromLog']=int(hit[1]) if hit else 0 if 'Mesh OK.' in txt else None
    pts=lists(mesh/'points','points');faces=lists(mesh/'faces','faces');own=lists(mesh/'owner','labels');nei=lists(mesh/'neighbour','labels')
    coupled=np.zeros(len(faces),bool);patches={}
    for name,block in re.findall(r'(\w+)\s*\{([^{}]+)\}',(mesh/'boundary').read_text()):
        t=re.search(r'\btype\s+(\w+);',block);n=re.search(r'\bnFaces\s+(\d+);',block);start=re.search(r'\bstartFace\s+(\d+);',block)
        if t and n and start:
            q=int(n[1]);i=int(start[1]);patches[name]=dict(type=t[1],faces=q)
            if t[1]=='cyclic':coupled[i:i+q]=True
    out['patches']=patches
    proxy=evaluate(pts,faces,own,nei,coupled)
    badset=mesh/'sets/cellDeterminant'
    truth=None;native_values=None
    if badset.exists():truth=set(map(int,lists(badset,'labels')))
    elif out['nativeCountFromLog']==0:truth=set()
    # Native field provides individual values even when no cellSet was written.
    field=next((p for p in case.glob('*/cellDeterminant') if p.is_file()),None)
    if field:
        f=field.read_text(errors='replace')
        m=re.search(r'internalField\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^)]*)\)',f,re.S)
        if m:
            v=np.fromstring(m[2],sep=' ')
            if len(v)==len(next(iter(proxy.values()))):out['nativeFieldCount']=int((v<.001).sum());truth=set(np.flatnonzero(v<.001));native_values=v
    out['nativeCellIdsAvailable']=truth is not None
    out['variants']={}
    for name,v in proxy.items():
        pred=set(np.flatnonzero(v<.001));r=dict(failed=len(pred),minimum=float(v.min()))
        if truth is not None:r.update(falseNegatives=len(truth-pred),falsePositives=len(pred-truth),truePositives=len(pred&truth))
        if native_values is not None:r['nativeMaxAbsoluteError']=float(np.max(np.abs(v-native_values)))
        out['variants'][name]=r
    out['conservativeProxyFailed']=int((np.minimum(proxy['openCFD2312SquaredArea'],proxy['allFaceDenominator'])<.001).sum())
    # Identify defects adjacent to an artificial lateral perimeter from native cell labels.
    if truth is not None and (case/'flat24.json').exists():
        q=json.loads((case/'flat24.json').read_text());cent=np.zeros((len(next(iter(proxy.values()))),3));count=np.zeros(len(cent))
        for i,f in enumerate(faces):
            c=pts[f].mean(axis=0);cent[own[i]]+=c;count[own[i]]+=1
            if i<len(nei):cent[nei[i]]+=c;count[nei[i]]+=1
        cent/=count[:,None];d=np.minimum(cent[:,:2]-pts[:,:2].min(axis=0),pts[:,:2].max(axis=0)-cent[:,:2]).min(axis=1)
        ix=np.array(sorted(truth),dtype=int);out['nativePerimeterDefects']=int((d[ix]<=q['panelEdgeM']*1.001).sum());out['nativeInteriorDefects']=int(len(ix)-out['nativePerimeterDefects'])
    return out
if __name__=='__main__':
    c=Path(sys.argv[1])
    try:o=audit(c)
    except Exception as e:o={'nativeCheckCompleted':False,'error':str(e),'scope':'calibration unavailable; not qualified'}
    (c/'quality24.json').write_text(json.dumps(o,indent=2))
