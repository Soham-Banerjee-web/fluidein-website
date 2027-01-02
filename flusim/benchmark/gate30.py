from pathlib import Path
import json,sys
def select(qualified):
    return next((k for k in ('structured','overset','hybrid','polyhedral') if qualified.get(k) is True),None)
def review(root,out):
    def read(p):return json.loads(p.read_text()) if p.is_file() else {}
    rows=[read(f) for f in root.rglob('component29.json')]
    expected={(kind,n) for kind,ns in [('gap',[6,10,14]),('junction',[6,10,14]),('hull',[24,32,48]),('part_rudder',[18,24]),('part_elevator',[18,24]),('part_aileron_port',[18]),('part_aileron_starboard',[18])] for n in ns}
    done={(r['component'],r['n']) for r in rows if r.get('passed') is True}
    smoke=any(read(f).get('nativeSmokePassed') is True for f in root.rglob('overset29.json'))
    coupons=[read(f) for f in root.rglob('flat24.json')]
    fixed=len(coupons)==18 and {(r.get('kind'),r.get('shape'),r.get('n')) for r in coupons if r.get('strictPassed') and r.get('calibrationPassed') and r.get('fixedDomain')}=={(k,b,n) for k in ('hex','prism') for b in ('flat','arc','double') for n in (20,40,60)}
    selected=None
    for path in sorted(root.rglob('interface26.json')):
        d=path.parent
        if d.name not in ('adaptive29-interface-tetgen-160','adaptive29-interface-tetgen-160-doubleY'):continue
        get=lambda k:read(d/(k+'.json'))
        q=get('quality24').get('variants',{}).get('openCFD2312SquaredArea',{})
        tr=get('transition25')
        if (get('topology27').get('passed') and get('topology27-final').get('passed') and get('interface26').get('exactRefinedInterface') and
            all(get(k).get('unresolved')==0 and get(k).get('boundaryPreserved') for k in ['cavity26','cavity26-post']) and
            get('hybrid20').get('strictTopologyPassed') and tr.get('accepted') and tr.get('after',{}).get('outsideTarget')==0 and
            q.get('falseNegatives')==q.get('falsePositives')==0 and q.get('nativeMaxAbsoluteError',1)<1e-9):
            selected=d.name.removeprefix('adaptive29-interface-');break
    structured=done==expected and len(rows)==len(expected)
    # Independent pilot eligibility. Tutorial and local blocks cannot stand in for a full assembly.
    families=dict(structured=structured,overset=smoke,hybrid=bool(selected),polyhedral=False)
    audits=[read(f) for f in root.rglob('audit30.json')]
    expectedFin={(a,False,.004) for a in (0,5,-5,10,-10,15,-15)}|{(0,True,.005),(0,True,.004)}
    finOK=len(audits)==len(expectedFin) and {(a['angle'],a['moving'],a['backgroundSpacing']) for a in audits if a.get('smokePassed') is True}==expectedFin
    result=dict(rudderStartupChecksPassed=finOK,oversetVehicleQualified=False,fixedCouponsPassed=fixed,structuredComponents=rows,missingOrRejected=sorted(expected-done),isolatedPilots=families,selectedBackend=selected,
        allowFullMeshCommissioning=bool(selected and fixed and structured and finOK),allowFullAuvSolver=False,scope='Only hybrid has a full-domain generator. Local structured passes and stock tutorial are independent from that gate.')
    out.write_text(json.dumps(result,indent=2))
    if not result["allowFullMeshCommissioning"]:raise SystemExit('HOLD: no qualified full-domain builder')
if __name__=='__main__':review(Path(sys.argv[1]),Path(sys.argv[2]))
