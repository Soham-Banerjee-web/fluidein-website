"""Evaluate native overset alternatives on one sealed mesh. Keep trial failures."""
from pathlib import Path
import json
import numpy as np
import proof34,bridge33,trace34,stencil33,pairs33,layers34,focus33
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
    require(native['zones']['hull']['holes']<n//2,'Widespread background loss')
    hits=proof34.lookup(np.loadtxt(d/'native33.coverage',dtype=np.int64,ndmin=2),mask)
    stages=None
    if {'allCellTypes_hole','allStencil_hole'}<=set(stats):
        stages=np.load(d/'native33.stages.npz')
        x,f,g=table['hull']
        trace=trace34.trace(x,f,{k:v for k,v in table.items() if k!='hull'},stages,mask[:n],d)
        rec['breaks']=trace['brokenFaces']
    if name=='inverse':
        require(stages is not None,'Missing inverse distance trace')
    # Volume weighting may not export inverseDistance debug fields. Audit its
    # realized native front and active donors directly, never invent an initial cut.
    finalStages=dict(allCellTypes_hole=mask[:n],allStencil_hole=(hits[:n]>=0).astype(np.int32))
    layers=layers34.audit(table,q,mask,finalStages,d)
    rec['twoLayers']=layers['complete']
    evidence=proof34.proof(table,q,mask,hits,d)
    (d/'proof34.json').write_text(json.dumps(evidence,indent=2,allow_nan=False))
    rec['nativeCoverage']=evidence['complete']
    import elevator34,hull33,donor33
    a,b,_=table['part_elevator']
    vertices=a.reshape(-1,3)[np.concatenate(list(hull33.slabs(a,b)))]
    witness=elevator34.WITNESS
    if q['design']=='rigid-snapshot34':witness=np.asarray(q['elevatorWitnessM'])
    hit,error=donor33.locate(vertices,witness[None])
    require(hit[0]>=0,'Elevator witness is outside final grid')
    cell=int(q['ranges']['part_elevator'][0]+hit[0])
    require(mask[cell]==0,'Elevator witness has no calculated host cell')
    rec['elevatorWitness']=dict(cell=cell,pointM=witness.tolist(),inversionResidualM=float(error[0]))
    rec['passed']=native['passed'] and layers['complete'] and evidence['complete'] and not rec.get('breaks',0)
    if stages is not None:
        rec['passed'] &= not any(x['firstWithoutCandidate'] or x['secondWithoutCandidate'] for x in trace['parts'].values())
    return rec

def run(root,compare=False):
    points,faces,q=bridge33.read_geometry(root)
    require(q['meshSha256']==focus33.digest(root/'constant/polyMesh') and q['nativeMeshOK'],'Unsealed mesh')
    table=trace34.blocks(points,faces,q)
    records={}
    for method in (['inverse','volume'] if compare else ['inverse']):
        try:records[method]=test(root,table,q,method)
        except (ValueError,OSError,KeyError) as exc:records[method]=dict(passed=False,error=str(exc))
    print('COMPARE34',records,flush=True)
    passing=[k for k,r in records.items() if r['passed']]
    summary=dict(meshSha256=q['meshSha256'],methods=records,staticEligible=passing,
                 nextTestMethod='cellVolumeWeight' if 'volume' in passing else None,solverQualified=False,
                 scope='Only named methods with complete geometry, final stencil, and two independent donor tests can proceed to further commissioning.')
    (root/'compare34.json').write_text(json.dumps(summary,indent=2,allow_nan=False))
    require(len(passing)==len(records),'An interpolation method failed static commissioning')
if __name__=='__main__':
    import sys
    require(sys.argv[1] in ('compare34','guard34'),'Bad probe selection')
    run(Path('vehicle33'),sys.argv[1]=='compare34')
