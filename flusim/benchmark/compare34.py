"""Evaluate native overset alternatives on one sealed mesh. Keep trial failures."""
from pathlib import Path
import json
import numpy as np
import bridge33,trace34,stencil33,pairs33,layers34,focus33
from gate32 import read,require

def test(root,table,q,name):
    d=root/'compare'/name
    require((d/'status').read_text().strip()=='0','Native execution failed')
    stats=pairs33.stages(d,q)
    mask=np.fromfile(d/'native33.mask',np.uint8)
    n=q['regions']['hull']['cells']
    require(len(mask)==q['cells'],'Truncated classification')
    try:stencil33.probe(root,d)
    except ValueError as exc:
        if str(exc)!='Unqualified native interpolation':raise
    native=read(root/('stencil33-'+name+'.json'))
    rec=dict(nativePassed=native['passed'],fields=list(stats),passed=False)
    if not {'allCellTypes_hole','allStencil_hole'}<=set(stats):
        rec['missingNativeStages']=True
        print('STAGES34 missing intermediate fields for',name)
        return rec
    stages=np.load(d/'native33.stages.npz')
    x,f,g=table['hull']
    trace=trace34.trace(x,f,{k:v for k,v in table.items() if k!='hull'},stages,mask[:n],d)
    rec['breaks']=trace['brokenFaces']
    require(trace['final']<n//2,'Widespread background loss')
    layers=layers34.audit(table,q,mask,stages,d)
    rec['twoLayers']=layers['complete']
    rec['passed']=native['passed'] and layers['complete'] and not trace['brokenFaces']
    return rec

def run(root):
    points,faces,q=bridge33.read_geometry(root)
    require(q['meshSha256']==focus33.digest(root/'constant/polyMesh') and q['nativeMeshOK'],'Unsealed mesh')
    table=trace34.blocks(points,faces,q)
    records={}
    for method in ['inverse','volume']:
        try:records[method]=test(root,table,q,method)
        except (ValueError,OSError,KeyError) as exc:records[method]=dict(passed=False,error=str(exc))
    print('COMPARE34',records,flush=True)
    summary=dict(meshSha256=q['meshSha256'],methods=records,solverQualified=False)
    (root/'compare34.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    require(any(r['passed'] for r in records.values()),'No method qualified for the static test')
if __name__=='__main__':run(Path('vehicle33'))
