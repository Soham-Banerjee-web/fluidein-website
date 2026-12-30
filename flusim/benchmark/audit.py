"""Audit archived v2606 data from the three independently run mesh levels."""
import sys,json,hashlib,base64,gzip
from pathlib import Path
from run import check_mesh, analyse, read_case, RegridRequired, monitor, compare, LIMITS

job,stl,geom=read_case(Path('case.zip'))
out={'archiveSha256':hashlib.sha256(Path('case.zip').read_bytes()).hexdigest(),'stlSha256':job['stlSha256'],
     'image':'opencfd/openfoam-run:2606@sha256:4229997e74defb81548222d511b8e3b95b98305e5df41b8e88b031813fe47eeb',
     'method':'Reprocess complete archived OpenFOAM logs and ASCII monitor files. Include axial force histories for the final 30 iterations and a diagnostic snapshot for each speed.',
     'levels':{}}
accepted={}
for label,run,jobno in [('pilot',52724047464,163176724501),('standard',52724047464,163176725181),('fine',52724637619,163178742413)]:
    root=Path(label)
    meta=json.loads((root/'meta.json').read_text())
    assert meta['job']==job and meta['geometry']==geom and meta['steps']==800
    files={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(root.rglob('*')) if p.is_file()}
    surface=(root/'mesh/log.surfaceCheck').read_text()
    assert 'Surface is closed' in surface and 'Surface is not self-intersecting' in surface
    mesh=meta['mesh']
    mesh.update(check_mesh((root/'mesh/log.checkMesh').read_text(),(root/'mesh/constant/polyMesh/boundary').read_text()))
    assert mesh['cells']<=mesh['cellLimit']
    print(label,mesh)
    result=out['levels'][label]={'run':run,'job':jobno,'filesSha256':files,'mesh':mesh,'speeds':[]}
    valid=[]
    for i,speed in enumerate(job['speeds']):
        d=root/('speed-%d'%i)
        raw=(d/'log.simpleFoam').read_text()
        hx=monitor(d/'postProcessing/hullForces','force.dat').read_text().splitlines()
        rec={'speed':speed,'iterations':800,'axialForce_N':[float(l.replace('(',' ').split()[1]) for l in hx if l.strip() and not l.startswith('#')][-30:]}
        rec['solverTail']=[s for s in raw.splitlines() if s.startswith(('Time = ','smoothSolver:','GAMG:','time step continuity','ExecutionTime = ','End'))][-11:]
        result['speeds'].append(rec)
        try:
            r=analyse(d,job,geom,speed,meta['steps'],raw)
        except RegridRequired as e:
            assert label=='pilot' and e.kind=='missing_probe'
            rec['rejected']=str(e)
            print(label,speed,rec['rejected'])
            continue
        assert abs(-sum(rec['axialForce_N'])/30-r['dragN'])<1e-8
        rec['quality']=r['quality']
        rec['dragN']=r['dragN']
        print(label,speed,r['dragN'],r['cd'])
        valid.append(r)
    if len(valid)==5:
        accepted[label]=valid
assert list(accepted)==['standard','fine']
changes,details=compare(accepted['standard'],accepted['fine'])
out['gridTest']={'limits':LIMITS,'maxima':changes,'pass':all(changes[k]<=LIMITS[k] for k in changes),'bySpeed':details}
print('Grid test',out['gridTest']['pass'],changes)
b=base64.b64encode(gzip.compress(json.dumps(out).encode())).decode()
for i in range(0,len(b),1400):print('EVIDENCE:'+b[i:i+1400])
Path('audit-results.json').write_text(json.dumps(out,indent=2))
