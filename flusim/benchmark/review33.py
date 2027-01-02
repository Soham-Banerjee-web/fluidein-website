"""Join the wall/controls/mesh evidence. A pass only permits further commissioning."""
import json,sys,re
from pathlib import Path
import numpy as np
import controls33,wall33,mesh33
from gate32 import require,read

DNS={'0550':'66ba256da33ac7401013d4c25d91d27bfecba4760c8a7cb43096c58572910e21',
     '1000':'4b6b3bb0e2ee01ae9c7184516113b001d46bbfd8abb893863d59c7cf651bfef5'}

def channel(report,reynolds):
    rows=report['cases']
    require(len(rows)==len(wall33.cases) and set((r['mode'],r['targetYPlus']) for r in rows)==set(wall33.cases),'Missing wall trial')
    require(report['vehicleQualified'] is False and report['referencePassed'] is True,'Unqualified reference')
    valid=set()
    for r in rows:
        y=r['targetYPlus']
        require(r['iterations']==wall33.ITER and r['source']['sha256']==DNS[reynolds] and
                r['wallResolved']==(r['mode']=='resolved') and r['productionEnabled'] is False,'Unexpected channel data')
        ok=(0<=r['frictionError']<=.05 and 0<=r['velocityProfileNRMSE']<=.05 and
            0<=r['pressureGradientDrift']<=.005 and abs(r['nativeYPlus'][2]/y-1)<.15 and
            abs(r['measuredYPlus']/y-1)<.15 and 0<=r['relativeShearVsResolved']<=.05 and
            0<=r['velocityVsResolved']<=.05 and r['passed'] is True)
        if r['wallResolved']:require(ok,'Failed low-Re reference')
        elif ok:valid.add((r['mode'],y))
    require(valid and valid==set(map(tuple,report['eligible'])),'Incorrect wall eligibility')
    return valid

def control(folder,name):
    old=read(folder/'control33.json')
    require(old['passed'] is True and old['surface']==name and old['angle']==0 and old['moving'] is True
            and old['vehicleQualified'] is False,'Control rejected')
    controls33.audit(folder)
    r=read(folder/'control33.json')
    require(r==old,'Control replay mismatch')
    f=r['frame'];rot=np.asarray(f['bodyToLocal']);pivot=rot@(np.array(f['hingeBodyM'])-f['meshOriginBodyM'])
    require(np.allclose(pivot,f['hingeLocalM'],atol=1e-10,rtol=0) and np.allclose(rot@f['axis'],f['axisLocal'])
            and f['inflow']==[-1.5,0,0] and np.isclose(np.linalg.det(rot),1),'Wrong hinge or inflow')
    dynamic=(folder/'constant/dynamicMeshDict').read_text()
    for field,key in [('origin','hingeLocalM'),('axis','axisLocal')]:
        vector=re.search(field+r'\s*\(([^()]*)\)',dynamic)
        require(vector and np.allclose(np.fromstring(vector[1],sep=' '),f[key],atol=1e-10,rtol=0),'Motion input mismatch')
    require('omega 0.5;' in dynamic,'Incorrect rotation rate')
    return dict(surface=name,sha=f['archiveSha256'],clock=r['timeHistory'],maxContinuity=r['maxContinuity'])

def verify_mesh(q,design):
    require(q['design']==design and q['nativeMeshOK'] is True and q['solverQualified'] is False and
            set(q['regions'])==set(mesh33.PARTS) and len(q['meshSha256'])==64 and
            q['cells']==sum(v['cells'] for v in q['regions'].values())<=q['cellLimit']<=4800000,'Mesh accounting or native evidence missing')
    require(q['overlap']['complete'] is True and q['overlap']['nativeStencilVerified'] is False,'Wrong overlap stage')
    for name in mesh33.PARTS[1:]:
        r=q['overlap']['surfaces'][name];g=q['regions'][name]
        require(g['minRadialClearanceM']>0 and g['audit']['invalid']==0 and
                r['centres']==r['contained']==g['wallFaces'] and r['missing']==0 and
                r['maxMapResidualM']<1e-10,'Uncovered fringe or invalid shell')
    return dict(cells=q['cells'],sha=q['archiveSha256'],digest=q['meshSha256'],design=design)

def review(folder):
    candidates=set.intersection(*(channel(read(folder/('walls33-'+k)/'wall-pairs33.json'),k) for k in DNS))
    require(('spalding',30) in candidates,'No common Spalding y+ 30 candidate')
    controls=[control(folder/('control33-'+k[5:]),k[5:]) for k in controls33.PARTS]
    grids=[]
    for design in mesh33.DESIGNS:
        root=folder/('mesh33-'+design)/'vehicle33'
        q=read(root/'assembly33.json')
        verify_mesh(q,design)
        mesh33.review(root)
        grids.append(verify_mesh(read(root/'assembly33.json'),design))
    require(len({v['sha'] for v in controls+grids})==1 and len({g['digest'] for g in grids})==2 and
            grids[0]['cells']<grids[1]['cells'],'Unmatched benchmark or duplicate grids')
    return dict(diagnosticPreflightPassed=True,eligibleWallTrials=sorted(candidates),controls=controls,grids=grids,
                fullSolverReleased=False,scope='Preflight only. Native assembled stencils, production mesh, vehicle y+ and flow convergence remain independent requirements.')

if __name__=='__main__':
    dest=Path('review33.json')
    try:out=review(Path(sys.argv[1]))
    except Exception as exc:
        dest.write_text(json.dumps(dict(diagnosticPreflightPassed=False,fullSolverReleased=False,error=str(exc)),indent=2))
        raise
    dest.write_text(json.dumps(out,indent=2,allow_nan=False))
    print('REVIEW33',out)
