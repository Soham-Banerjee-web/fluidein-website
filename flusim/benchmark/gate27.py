"""Evidence review: strict local topology and full-geometry commissioning remain separate."""
import json,sys
from pathlib import Path
def review(root,dest):
    rows=[]
    for f in root.rglob('flat24.json'):rows.append(json.loads(f.read_text()))
    expected={(kind,shape,n) for kind in ('prism','hex') for shape in ('flat','arc','double') for n in (20,40,60)}
    actual={(r['kind'],r['shape'],r['n']) for r in rows}
    good=actual==expected and len(rows)==len(expected) and all(r.get('strictPassed') and r.get('calibrationPassed') and r['fixedDomain'] for r in rows)
    interfaces=[]
    for f in root.rglob('interface26.json'):
        a=json.loads(f.read_text());p=f.parent
        def read(n):return json.loads((p/n).read_text()) if (p/n).exists() else {}
        top=read('topology27.json');final=read('topology27-final.json');ca=read('cavity26.json');post=read('cavity26-post.json');h=read('hybrid20.json');tr=read('transition25.json');q=read('quality24.json').get('variants',{}).get('openCFD2312SquaredArea',{})
        passed=bool(top.get('passed') and final.get('passed') and a.get('exactRefinedInterface') and ca.get('boundaryPreserved') and ca.get('unresolved')==0 and post.get('unresolved')==0 and h.get('strictTopologyPassed') and tr.get('accepted') and tr.get('after',{}).get('outsideTarget')==0 and q.get('falseNegatives')==q.get('falsePositives')==0 and q.get('nativeMaxAbsoluteError',1)<1e-9)
        interfaces.append(dict(artifact=p.name,passed=passed,interface=a,cavity=ca,post=post))
    qualified=[x['artifact'] for x in interfaces if x['passed'] and ('tetgen-160' in x['artifact'])]
    selected=('tetgen-160' if 'adaptive27-interface-tetgen-160' in qualified else 'tetgen-160-doubleY' if 'adaptive27-interface-tetgen-160-doubleY' in qualified else None)
    ready=bool(good and selected)
    dest.write_text(json.dumps(dict(fixedFixtures=rows,missing=sorted(expected-actual),allFixedCouponsPassed=good,isolatedInterfaces=interfaces,allowFullMeshCommissioning=ready,selectedBackend=selected,allowFullAuvSolver=False,wallModeProductionEnabled=False),indent=2))
    if not ready:raise SystemExit('HOLD: fixed coupons or locked prism/tetra interface not independently qualified')
if __name__=='__main__':review(Path(sys.argv[1]),Path(sys.argv[2]))


