"""Rebuild a complete 3D operating table on successive grids, with matched loads."""
import argparse
import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

from foamcase import environment, require
import sweep

LIMIT = .05
ABS_LIMIT = {'forceN':.02,'momentNm':.002}  # Engineering defaults, N and N m.
ORDER = ['pilot','standard','fine','finer']
AXES = ['speed','alphaDeg','betaDeg','rudderDeg','elevatorDeg','aileronDeg','rpm']
CONTROLS = ('rudderDeg','elevatorDeg','aileronDeg')
FIXED = ('speed','alphaDeg','betaDeg','rpm')


def vector(v):
    return (type(v) in (list,tuple) and len(v)==3 and
            all(type(k) in (float,int) and math.isfinite(k) for k in v))


def delta(first,last):
    require(vector(first) and vector(last),'Expected three finite load components')
    return [b-a for a,b in zip(first,last)]


def increments(row,trim):
    """Both records must use the same reference origin and body frame."""
    out={k:delta(trim[k],row[k]) for k in ABS_LIMIT}
    if 'hingeMomentNm' in row and 'hingeMomentNm' in trim:
        out['hingeMomentNm']=row['hingeMomentNm']-trim['hingeMomentNm']
    return out


def threshold(change,fine,absolute):
    """Use a dimensional floor for near-zero quantities."""
    require(math.isfinite(change) and math.isfinite(fine),'Non-finite load change')
    allowed=absolute+LIMIT*abs(fine)
    return dict(delta=change,fine=fine,limit=allowed,**{'pass':abs(change)<=allowed})


def axis_checks(a,b):
    checks={}
    for k,atol in ABS_LIMIT.items():
        for axis,d,f in zip('xyz',delta(a[k],b[k]),b[k]):
            checks[k+'.'+axis]=threshold(d,f,atol)
    if 'hingeMomentNm' in a or 'hingeMomentNm' in b:
        require('hingeMomentNm' in a and 'hingeMomentNm' in b,'Missing hinge moment')
        key='hingeMomentNm'
        checks[key]=threshold(b[key]-a[key],b[key],ABS_LIMIT['momentNm'])
    return {'checks':checks,'failed':[key for key,v in checks.items() if not v['pass']]}


def trim_index(points):
    """Neutral means zero fin angles at fixed speed, incidence, drift and shaft rate."""
    return {tuple(row[x] for x in FIXED):i for i,row in enumerate(points)
            if not any(row[k] for k in CONTROLS)}


def evidence(row, patches, parts):
    """Return evidence gaps without granting historical rows new credentials."""
    missing=[]
    quality=row.get('quality',{})
    wall=quality.get('yPlus',{})
    warnings=[]
    if set(wall)!=patches:
        missing.append('Incomplete patch y+ data')
    for name,stats in wall.items():
        mean=stats.get('mean')
        if not isinstance(mean,(int,float)) or not 0<mean<1e8:
            missing.append('Invalid mean y+ for '+name)
        elif not 30<=mean<=300:
            warnings.append(f"{name} mean y+ {mean:.2f} outside 30–300")
    if set(row.get('patchLoads',{}))!=patches:
        missing.append('Missing component load monitors')
    else:
        for key in ['forceN','pressureForceN','viscousForceN','momentNm',
                    'pressureMomentNm','viscousMomentNm']:
            solids=list(row['patchLoads'].values())
            if not all(vector(p.get(key)) for p in solids+[row]):
                missing.append('Missing component series '+key)
                continue
            if any(abs(math.fsum(vals)-total)>1e-5*max(1,math.fsum(map(abs,vals)))
                   for total,vals in zip(row[key],zip(*(p[key] for p in solids)))):
                missing.append('Component sum mismatch '+key)
    for name,record in [('combined',row),*row.get('patchLoads',{}).items()]:
        try:
            missing.extend(sweep.steady_issues(name,record))
        except ValueError as error:
            missing.append(str(error))
        for suffix in ('ForceN','MomentNm'):
            fields = [record.get(key) for key in
                      (suffix[0].lower()+suffix[1:],'pressure'+suffix,'viscous'+suffix)]
            if all(vector(v) for v in fields) and any(
                    abs(t-p-v)>1e-5*max(1,abs(p)+abs(v)) for t,p,v in zip(*fields)):
                missing.append('Pressure and shear mismatch '+name+' '+suffix)
    for part in parts:
        patch='part_'+part['name']
        if part['name'] not in sweep.HINGES or patch not in row.get('patchLoads',{}):
            continue
        record=row['patchLoads'][patch]
        axis,pivot=part.get('axis'),part.get('pivot')
        if not (vector(axis) and math.hypot(*axis)>1e-9 and vector(pivot)):
            missing.append('Missing hinge geometry '+patch)
            continue
        if all(vector(record.get(key)) for key in ('forceN','momentNm','pressureForceN',
                                                   'pressureMomentNm','viscousForceN','viscousMomentNm')):
            for key,expected in sweep.hinge_loads(record,pivot,axis).items():
                if type(record.get(key)) not in (int,float) or not math.isclose(
                        record[key],expected,abs_tol=1e-8,rel_tol=1e-6):
                    missing.append('Missing or inconsistent '+patch+' '+key)
    return missing,warnings


def evaluate_point(a,b,parts=(),neutral=None):
    """Compare matching load records including independent, matched control increments.

    This entry point also accepts individual job summaries from split runs.
    Callers must verify identical geometry, water, model and scheme for the pair.
    """
    require(all(type(a.get(x)) in (int,float) and math.isfinite(a[x]) and a[x]==b[x]
                for x in AXES),'Changed inputs or order')
    require(a['propellerThrustN']==b['propellerThrustN'],'Changed actuator disk')
    require(all(item.get('quality',{}).get('converged') is True for item in (a,b)),
            'Unscreened load record')
    patches={'hull'}|{'part_'+part['name'] for part in parts}
    f=relative(a['forceN'],b['forceN'])
    t=relative(a['momentNm'],b['momentNm'])
    vectors=all(v is not None and v<=LIMIT for v in (f,t))
    axes=axis_checks(a,b)
    gaps=[]
    warnings=[]
    component={}
    # Existing bare-hull, aggregate-only histories have no control patches.
    if parts or a.get('patchLoads') or b.get('patchLoads'):
        for label,row in [('coarse',a),('fine',b)]:
            missing,warn=evidence(row,patches,parts)
            gaps.extend(label+' '+problem for problem in missing)
            warnings.extend(label+' '+warning for warning in warn)
        for p in sorted(patches):
            if all(p in row.get('patchLoads',{}) for row in (a,b)):
                component[p]=axis_checks(a['patchLoads'][p],b['patchLoads'][p])
    inc=None
    active=[k for k in CONTROLS if b[k]]
    if active:
        if not neutral:
            gaps.append('Need zero control angles at the same speed, alpha, beta and rpm')
        else:
            u,v=neutral
            for case,trim in ((a,u),(b,v)):
                require(all(trim[k]==case[k] for k in FIXED) and all(trim[x]==0 for x in CONTROLS)
                        and trim['propellerThrustN']==case['propellerThrustN'],
                        'Mismatched neutral condition')
                if 'mesh' in case:
                    require(case['mesh']['resolution']==trim['mesh']['resolution'],
                            'Neutral and deflected grids differ')
                require(trim.get('quality',{}).get('converged') is True, 'Unscreened neutral record')
                missing,warn=evidence(trim,patches,parts)
                gaps.extend('neutral '+problem for problem in missing)
                warnings.extend('neutral '+warning for warning in warn)
            left,right=increments(a,u),increments(b,v)
            inc=dict(activeControls=active,coarse=left,fine=right,**axis_checks(left,right))
            # One-sided secants use radians. Combined trials cannot identify
            # a single fin derivative without matching single-input trials.
            if len(active)==1:
                angle=math.radians(b[active[0]])
                inc['finePerRadian']={key:[v/angle for v in right[key]] for key in ABS_LIMIT}
            inc['patches']={}
            for name in sorted(patches):
                if all(name in pt.get('patchLoads',{}) for pt in (a,b,u,v)):
                    i,j,k,l=[pt['patchLoads'][name] for pt in (a,b,u,v)]
                    inc['patches'][name]=axis_checks(increments(i,k),increments(j,l))
                else:
                    gaps.append('Missing neutral or deflected patch '+name)
            inc['pass']=not inc['failed'] and not any(x['failed'] for x in inc['patches'].values()) and not gaps
    return dict(forceChange=f,momentChange=t,deltaForceN=delta(a['forceN'],b['forceN']),
                deltaMomentNm=delta(a['momentNm'],b['momentNm']),vectorsPass=vectors,
                axes=axes,patches=component,controlIncrement=inc,missingEvidence=gaps,
                wallWarnings=warnings,
                **{'pass':vectors and not gaps and not axes['failed'] and
                    not any(x['failed'] for x in component.values()) and (inc is None or inc['pass'])})

def relative(a,b):
    require(all(vector(v) for v in (a,b)),
            'Each force and moment needs three finite components')
    delta=math.dist(a,b)
    scale=math.hypot(*b)
    # A zero reference is either matched exactly or fails. Do not hide a
    # spurious moment by normalizing it against the much larger axial force.
    return delta/scale if scale else (0 if not delta else None)

def resolution_issue(point, patches):
    """Old results remain readable but cannot establish achieved resolution."""
    m=point['mesh']
    try:
        counts={int(k):v for k,v in m['levelCounts'].items()}
        if (not counts or any(type(v)!=int or v<0 for v in counts.values())
                or sum(counts.values())!=m['cells']):
            return 'Missing or inconsistent achieved cell counts'
        highest=max(k for k,v in counts.items() if v)
        if highest!=m['highestReportedLevel']:
            return 'Highest level differs from final cell counts'
        if any(set(m[key])!=patches for key in ('patchFaces','patchLayers','patchTargets')):
            return 'Missing patch resolution data'
        for patch in sorted(patches):
            layer=m['patchLayers'][patch]
            t=m['patchTargets'][patch]
            level=t['level']
            if (not highest>=level>=m['surfaceLevel']+int(patch!='hull')
                    or not math.isclose(t['cell'],m['targetSurfaceCell']*2**(m['surfaceLevel']-level))
                    or sum(v for k,v in counts.items() if k>=level)<m['patchFaces'][patch]/4):
                return 'Insufficient surface refinement for '+patch
            if (not layer['targetLayers']==3 or not 1.5<=layer['meanLayers']<=3
                    or not 50<=layer['thicknessPercent']<=150 or not layer['meanThicknessM']>0):
                return 'Insufficient layer support for '+patch
        if point['rpm']:
            disk=m['diskTarget']
            q=point['quality']
            if not (highest>=disk['level'] and disk['cell']>0 and q['diskCells']>=20
                    and q['diskCells']>=.5*disk['expectedCells']
                    and math.isclose(disk['expectedCells'],q['targetDiskVolume']/disk['cell']**3)
                    and .65<=q['diskVolume']/q['targetDiskVolume']<=1.35):
                return 'Insufficient actuator disk support'
    except (KeyError, TypeError, ValueError, OverflowError, ZeroDivisionError):
        return 'Missing or malformed final mesh evidence'
    return ''

def check_water(physics):
    """Equal metadata on two grids does not establish internal consistency."""
    require(type(physics) is dict, 'Missing database physics')
    for key, lo, hi in (('rho',800,1300), ('nu',1e-7,2e-5), ('diameter',.07999,1.00001)):
        require(type(physics.get(key)) in (int,float) and lo <= physics[key] <= hi,
                'Invalid database '+key)
    env=environment(physics) or {}
    for key,expected in (('inletIntensity',env.get('inletIntensity',.01)),
                         ('mixingLength',env.get('lengthScaleM',.07*physics['diameter']))):
        require(type(physics.get(key)) in (int,float) and
                math.isclose(physics[key],expected,rel_tol=1e-8),'Inconsistent database '+key)

def compare(a,b):
    require(a['schema']==b['schema']=='flusim.foam.database.v1'
            and a['status']==b['status']=='accepted','Expected two screened databases')
    for k in ['jobId','archiveSha256','stlSha256','solver','physics','parts','propeller','loadScope']:
        require(a[k]==b[k],'Different '+k)
    check_water(a['physics'])
    check_water(b['physics'])
    require(0<len(a['conditions'])==len(b['conditions']),'Missing operating points')
    for table in (a,b):
        rows=table['conditions']
        require(len({tuple(r[k] for k in AXES) for r in rows})==len(rows),'Duplicate operating points')
        require(len({r['mesh']['resolution'] for r in rows})==1,'Mixed resolutions within a table')
    results=[]
    trims=trim_index(a['conditions'])
    for p,q in zip(a['conditions'],b['conditions']):
        require(all(p[x]==q[x] and math.isfinite(q[x]) for x in AXES),'Changed inputs or order')
        require(p['quality']['converged'] is True and q['quality']['converged'] is True,
                'Unscreened point')
        m,n=p['mesh'],q['mesh']
        require(ORDER.index(n['resolution'])==ORDER.index(m['resolution'])+1
                and n['cells']>m['cells']>0 and n['targetSurfaceCell']<m['targetSurfaceCell'],
                'Expected adjacent increasing mesh resolutions')
        require(p['propellerThrustN']==q['propellerThrustN'],'Changed actuator disk')
        patches={'hull'}|{'part_'+part['name'] for part in a['parts']}
        issue=resolution_issue(p,patches) or resolution_issue(q,patches)
        if not issue and any(n['patchTargets'][k]['cell']>=m['patchTargets'][k]['cell'] for k in patches):
            issue='Component cell sizes did not decrease'
        if not issue and q['rpm'] and n['diskTarget']['cell']>=m['diskTarget']['cell']:
            issue='Actuator disk cell size did not decrease'
        trim=trims.get(tuple(p[x] for x in FIXED))
        neutral=(a['conditions'][trim],b['conditions'][trim]) if trim is not None else None
        verdict=evaluate_point(p,q,a['parts'],neutral)
        results.append({**{x:q[x] for x in AXES},'coarseCells':m['cells'],'fineCells':n['cells'],
                        **verdict,'resolutionIssue':issue,'pass':not issue and verdict['pass']})
    return {'from':a['conditions'][0]['mesh']['resolution'],'to':b['conditions'][0]['mesh']['resolution'],
            'limit':LIMIT,'absolute':ABS_LIMIT,'pass':all(d['pass'] for d in results),'points':results}

def refine(opts):
    root=opts.out.resolve()
    require(not root.exists(),'Choose a new output folder')
    _,manifest,_,_=sweep.read_sweep(opts.archive)
    conditions=manifest['conditions']
    trims=trim_index(conditions)
    unmatched=[i+1 for i,p in enumerate(conditions) if tuple(p[x] for x in FIXED) not in trims]
    if unmatched:
        print('Control comparison cannot pass. Add a zero-angle reference at the same speed, '
              'alpha, beta and rpm for rows '+str(unmatched)+'. Existing rows can still be examined.')
    root.mkdir(parents=True)
    records=[]
    prev=None
    # A two-grid short circuit would accept the very first passing comparison.
    extra=getattr(opts,'finer',False)
    plan=ORDER[0 if (opts.pilot or not extra) else 1:4 if extra else 3]
    required=2
    for name in plan:
        stage=root/name
        args=SimpleNamespace(**{**vars(opts),'out':stage,'pilot':name=='pilot','fine':name=='fine','finer':name=='finer',
                                'resume':False,'limit':sweep.MAX_ROWS})
        sweep.batch(args)
        if opts.prepare:continue
        db=json.loads((stage/'database.json').read_text())
        if prev is not None:
            comparison=compare(prev,db)
            records.append(comparison)
            sweep.save(root/'mesh-comparison.json',records)
            if len(records)>=required and all(x['pass'] for x in records[-required:]):
                db['loadMeshComparison']=comparison
                db['loadMeshHistory']=records
                sweep.save(root/'database.json',db)
                return
        prev=db
    require(opts.prepare,'3D load, trim or resolution checks failed. Only individual grids were saved. See mesh-comparison.json')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--pilot',action='store_true',help='Start with pilot also when --finer is used')
    p.add_argument('--finer',action='store_true',help='Include a higher-cost grid after fine for confirmation')
    p.add_argument('--upwind',action='store_true')
    p.add_argument('--gap-cells',type=int,default=0,choices=[0,3,4,5,6,7,8],help='add local fin gap boxes for every grid and deflection')
    p.add_argument('--prepare',action='store_true')
    p.add_argument('--timeout',type=int,default=7200)
    p.add_argument('--iterations',type=int,default=1900)
    p.add_argument('--min-free-gb',type=float,default=1)
    try:
        refine(p.parse_args())
    except (ValueError,OSError,KeyError,RuntimeError) as error:
        sys.exit('3D refinement stopped. '+str(error))

if __name__=='__main__':main()
