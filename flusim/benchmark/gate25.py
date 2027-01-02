"""Regression and fail-closed qualification for Adaptive25."""
import json,sys
from pathlib import Path
import gate24
def gate(p):
    gate24.gate(p)
    a=json.loads((p/'quality24.json').read_text());v=a['variants']['openCFD2312SquaredArea']
    assert v['falseNegatives']==v['falsePositives']==0 and v['nativeMaxAbsoluteError']<1e-9
    q=json.loads((p/'flat24.json').read_text());q['calibrationPassed']=True;(p/'flat24.json').write_text(json.dumps(q,indent=2))
def review(root,dest):
    rows=[]
    for f in root.rglob('flat24.json'):
        q=json.loads(f.read_text());rows.append(q)
    expected={(k,r,True,0.) for k,rr in [('prism',(64,128,256,746)),('hex',(32,64,128,256,746))] for r in rr}
    expected|={(k,r,False,0.) for k,rr in [('prism',(8,32,746)),('hex',(32,746))] for r in rr}
    expected|={(k,8,False,b) for k in ('prism','hex') for b in (.1,.25,.5)}
    actual={(x['kind'],x['requestedRatio'],x['periodic'],x['bendRadians']) for x in rows}
    interfaces=[]
    for f in root.rglob('hybrid20.json'):
        q=json.loads(f.read_text());t=f.parent/'transition25.json';a=f.parent/'quality24.json'
        v=json.loads(a.read_text()).get('variants',{}).get('openCFD2312SquaredArea',{}) if a.exists() else {}
        tr=json.loads(t.read_text()) if t.exists() else {}
        interfaces.append(dict(artifact=f.parent.name,passed=bool(q.get('strictTopologyPassed') and tr.get('accepted') and tr.get('after',{}).get('outsideTarget')==0 and v.get('falseNegatives')==v.get('falsePositives')==0 and v.get('nativeMaxAbsoluteError',1)<1e-9)))
    # Wall-mode validation never implicitly qualifies the wall-resolved model.
    allflat=actual==expected and len(rows)==len(expected) and all(x.get('strictPassed') and x.get('calibrationPassed') for x in rows)
    ready=bool(allflat and any(x['passed'] and x['artifact'].endswith('tetgen-160') for x in interfaces))
    out=dict(cases=rows,missing=sorted(expected-actual),allCouponsPassed=allflat,isolatedInterfaces=interfaces,allowFullMeshCommissioning=ready,allowFullAuvSolver=False,wallModeProductionEnabled=False)
    dest.write_text(json.dumps(out,indent=2))
    if not ready:raise SystemExit('HOLD: incomplete or unqualified isolated evidence. Full-AUV commissioning not authorised.')
if __name__=='__main__':
    if sys.argv[1]=='gate':gate(Path(sys.argv[2]))
    else:review(Path(sys.argv[2]),Path(sys.argv[3]))
