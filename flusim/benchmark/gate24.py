"""Strict manufactured-fixture gate and fail-closed consolidated review."""
import json,sys
from pathlib import Path
def gate(p):
    import run
    q=json.loads((p/'flat24.json').read_text())
    a=json.loads((p/'quality24.json').read_text())
    assert a['nativeCheckCompleted'] and a['nativeCellIdsAvailable'],'Missing native determinant evidence'
    assert a['nativeCountFromLog']==0,'Native determinant defects'
    if q['periodic']:
        for x in ('xmin','xmax','ymin','ymax'):
            assert a['patches']['cyclic_'+x]=={'type':'cyclic','faces':q['n']*q['layers']},'Missing cyclic topology'
    m=run.check_mesh((p/'log.checkMesh').read_text(),(p/'constant/polyMesh/boundary').read_text())
    assert m['cells']==q['cells'] and m['maxNonOrtho']<=65 and m['maxSkew']<=4
    q.update(strictPassed=True,metrics=m)
    (p/'flat24.json').write_text(json.dumps(q,indent=2))
def review(p,dest):
    rows=[]
    for f in p.rglob('flat24.json'):
        q=json.loads(f.read_text());v=f.parent/'quality24.json';a=json.loads(v.read_text()) if v.exists() else {}
        rows.append({**q,'quality':a})
    expected={(k,r,m) for k in ('prism','hex') for m,rr in [(True,(8,16,32,64,128,256,746)),(False,(8,32,746))] for r in rr}
    actual={(r['kind'],r['ratio'],r['periodic']) for r in rows}
    qualified={k:sorted(r['ratio'] for r in rows if r['kind']==k and r['periodic'] and r.get('strictPassed')) for k in ('prism','hex')}
    interfaces=[]
    for f in p.rglob('interface24.json'):
        q=json.loads(f.read_text());q['artifact']=f.parent.name
        h=f.parent/'hybrid20.json';q['strictPassed']=h.exists() and json.loads(h.read_text()).get('strictTopologyPassed',False)
        interfaces.append(q)
    output={'fixtures':sorted(rows,key=lambda r:(r['kind'],r['periodic'],r['ratio'])),'testedPassingPeriodicRatios':qualified,
          'missingFixtures':sorted(expected-actual),'interfaces':interfaces,'fullAuvCommissioningAuthorized':False,
          'note':'Passing discrete ratios are not a universal limit; curved-wall checks and native commissioning required.'}
    dest.write_text(json.dumps(output,indent=2))
    assert actual==expected and len(rows)==len(expected),'Missing or duplicate controlled fixtures'
    assert len(interfaces)>=1 and any(q['strictPassed'] for q in interfaces),'No independently qualified isolated hybrid interface'
    assert all(qualified.values()),'No passing tested periodic ratio for at least one topology'
if __name__=='__main__':
    if sys.argv[1]=='gate':gate(Path(sys.argv[2]))
    else:review(Path(sys.argv[2]),Path(sys.argv[3]))
