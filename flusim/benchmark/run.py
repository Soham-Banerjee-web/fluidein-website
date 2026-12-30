#!/usr/bin/env python3
"""Local, serial OpenFOAM.com runner for bounded Flusim case archives."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
from statistics import fmean
import subprocess
import sys
import zlib
from zipfile import BadZipFile

from foamcase import read_case, probes, require, write_mesh, write_flow


VERSIONS = ('2412', '2606')
LIMITS = {'maxDragChange': .05, 'maxWakeChange': .02, 'maxTIChange': .01, 'maxLocalChange': .05}
WINDOW = 30
NUM = r'[-+0-9.eE]+'


class RegridRequired(ValueError):
    """Only identified grid-dependent failures may advance to another mesh."""

    def __init__(self, kind, message):
        super().__init__(message)
        self.kind = kind


def launch(case, application, *arguments):
    log = case/('log.'+application)
    print(f'{case.name}  {application}  ->  {log}', flush=True)
    with log.open('xb') as stream:
        result = subprocess.run([application, *arguments], cwd=case, stdin=subprocess.DEVNULL,
                                stdout=stream, stderr=subprocess.STDOUT, check=False)
    require(result.returncode == 0, f'{application} failed ({result.returncode}). Inspect {log}')
    output = log.read_text(errors='replace')
    require(re.search(r'(?m)^\s*End\s*$', output) and 'FOAM FATAL' not in output,
            f'{application} did not finish cleanly. Inspect {log}')
    return output


def read_number(text, pattern, label):
    match = re.search(pattern, text, re.M | re.I)
    require(match, 'Missing '+label)
    value = float(match.group(1))
    require(math.isfinite(value), 'Invalid '+label)
    return value


def check_mesh(output, boundary):
    regions = read_number(output, r'Number of regions:\s*(\d+)', 'cell regions')
    cells = int(read_number(output, r'^\s*cells:\s*(\d+)', 'cell count'))
    ortho = read_number(output, r'non-orthogonality\s+Max:\s*('+NUM+')', 'non-orthogonality')
    skew = read_number(output, r'Max skewness\s*=\s*('+NUM+')', 'skewness')
    patch = re.search(r'\bhull\s*\{([^}]+)\}', boundary)
    require(patch and re.search(r'\btype\s+wall\s*;', patch[1]), 'Missing hull wall in mesh')
    faces = int(read_number(patch[1], r'\bnFaces\s+(\d+)', 'hull faces'))
    require(cells > 0 and regions == 1 and faces > 0 and ortho >= 0 and skew >= 0,
            'Invalid mesh topology or incomplete quality metrics. Inspect log.checkMesh')
    ok = 'Mesh OK.' in output and 'Failed ' not in output
    reported_failure = re.search(r'Failed\s+[1-9]\d*\s+mesh checks?\b', output)
    if (ok or reported_failure) and (faces < 100 or ortho > 70 or skew > 4):
        raise RegridRequired('mesh_quality', f'Mesh outside limits: hull faces {faces}, '
                             f'non-orthogonality {ortho:g}, skewness {skew:g}. See log.checkMesh')
    require(ok, 'checkMesh failed. See log.checkMesh')
    return {'cells': cells, 'maxNonOrtho': ortho, 'maxSkew': skew, 'hullFaces': faces}


def swirl_ratio(case, steps, speed, expected=None):
    """Bound actual forbidden velocity, including cells away from probes."""
    raw=(case/str(steps)/'U').read_text()
    match=re.search(r'internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;', raw, re.S)
    require(match, 'Expected the final ASCII internal velocity field for the wedge')
    vals=re.findall(r'\(\s*('+NUM+r')\s+('+NUM+r')\s+('+NUM+r')\s*\)',match[2])
    require(len(vals)==int(match[1])>0,'Incomplete velocity field')
    require(expected is None or len(vals)==expected, 'Velocity list disagrees with checkMesh cell count')
    ratio=max(abs(float(row[2])) for row in vals)/speed
    print('Peak cell swirl / inlet speed:',ratio)
    require(ratio <= 1e-7, 'Non-negligible swirl on an axisymmetric zero-swirl case')
    return ratio


def solver_quality(log, steps, version='2606', swirl=None, *, planar=False):
    require(version in VERSIONS and re.search(
            r'(?:OPENFOAM\s*=\s*|OpenFOAM-|Version\s*:\s*)v?'+version+r'\b', log, re.I),
            'Could not confirm the active OpenFOAM.com version in solver banner')
    require(re.search(r'(?m)^\s*End\s*$', log) and not re.search(
        r'FOAM FATAL|floating point exception(?! trapping enabled \(FOAM_SIGFPE\)\.)|\b(?:nan|inf)\b', log, re.I),
        'Solver incomplete or non-finite. See log.simpleFoam')
    blocks = re.split(r'(?m)^Time\s*=\s*(\d+)\s*$', log)
    times, records = blocks[1::2], blocks[2::2]
    require([int(x) for x in times] == list(range(1, steps+1)),
            'Missing or unexpected solver iteration')
    peak, continuity = {}, 0.0
    for record in records[-10:]:
        require('bounding k,' not in record and 'bounding omega,' not in record,
                'Turbulence clipping persists. Inspect inlet turbulence and mesh')
        for field in (('Ux','Uy','p','k','omega') if planar else ('Ux', 'Uy', 'Uz', 'p', 'k', 'omega')):
            # First pressure solve per SIMPLE iteration, before any corrections.
            value = read_number(record, r'Solving for '+field+r',\s*Initial residual\s*=\s*('+NUM+')',
                                field+' initial residual')
            # Zero-swirl wedge has only two physical momentum equations.
            # Preserve Uz's raw residual and use an absolute whole-field test for this zero mode.
            constrained = field == 'Uz' and swirl is not None and 0 <= swirl <= 1e-7
            require(0 <= value and (constrained or value <= (.001 if field == 'p' else .0001)),
                    f'{field} initial residual {value:g} too high. Try --iterations 1600 or --fine')
            peak[field] = max(peak.get(field, 0), value)
        local = read_number(record, r'continuity errors\s*:\s*sum local\s*=\s*('+NUM+')',
                            'local continuity error')
        require(0 <= local <= 1e-4, 'Continuity error too high. Inspect log.simpleFoam')
        continuity = max(continuity, local)
    return {'maxInitialResidualLast10': peak, 'maxLocalContinuityLast10': continuity}


def rows(path, columns, steps, missing=None):
    """Read native ASCII monitors, accepting vectors with or without parentheses."""
    result = []
    missing_columns = None
    for line in path.read_text().splitlines():
        data = line.split('#', 1)[0].strip()
        if not data:
            continue
        values = list(map(float, data.replace('(', ' ').replace(')', ' ').split()))
        require(len(values) == columns+1, f'Missing or extra columns in {path}')
        require(values[0] == len(result)+1, f'Missing or duplicate iteration in {path}')
        row = values[1:]
        # Recognise only OpenCFD's negative fixed-location sentinel. A point
        # outside a stationary mesh must be absent for the entire solve.
        absent = {i for i, x in enumerate(row) if missing is not None and x == -1e300}
        require(all(math.isfinite(x) and (abs(x) < 1e20 or i in absent) for i, x in enumerate(row)),
                f'Invalid or non-finite values in {path}')
        if missing_columns is None:
            missing_columns = absent
        require(absent == missing_columns, f'Intermittent invalid sample in {path}')
        result.append(row)
    require(len(result) == steps, f'Expected {steps} iterations in {path}')
    if missing_columns:
        missing.update(missing_columns)
        # Screen every other location before handling the rejected point.
        # These data are never transferred to a result when a point is absent.
        return [[x for i, x in enumerate(r) if i not in missing_columns] for r in result[-WINDOW:]]
    return result[-WINDOW:]


def load_vectors(path, steps):
    data = rows(path, 9, steps)
    for values in data:
        scale = max(1, *map(abs, values))
        require(all(abs(values[i]-values[i+3]-values[i+6]) < 1e-6*scale for i in range(3)),
                f'Total disagrees with pressure + viscous in {path}')
    mean = list(map(fmean, zip(*data)))
    return [mean[i:i+3] for i in (0, 3, 6)], data


def monitor(folder, name):
    # OpenFOAM objects can choose the start time or their first write time.
    matches = list(folder.glob('*/'+name))
    if not matches:
        raise FileNotFoundError(f'Missing {name} in {folder}. Inspect log.simpleFoam')
    require(len(matches) == 1, f'Ambiguous {name} in {folder}')
    return matches[0]


def wall_units(post, steps):
    path = monitor(post/'wall', 'yPlus.dat')
    lines = [line.split() for line in path.read_text().splitlines()
             if line.strip() and not line.lstrip().startswith('#')]
    require(lines and len(lines[-1]) == 5 and lines[-1][1] == 'hull'
            and float(lines[-1][0]) == steps, 'Missing final hull y+ statistics')
    low, high, mean = map(float, lines[-1][2:])
    require(0 <= low <= mean <= high < 1e8 and mean > 0, 'Invalid wall y+ range')
    return {'min': low, 'max': high, 'mean': mean}


def analyse(case, job, geom, speed, steps, log, version='2606', wedge=False, cell_count=None):
    swirl = swirl_ratio(case,steps,speed,cell_count) if wedge else None
    quality = solver_quality(log, steps, version,swirl)
    if wedge:
        quality.update(maxCellSwirlFraction=swirl,swirlLimit=1e-7)
    post = case/'postProcessing'
    forces = post/'hullForces'
    (force, pressure, viscous), history = load_vectors(monitor(forces, 'force.dat'), steps)
    (moment, _, _), _ = load_vectors(monitor(forces, 'moment.dat'), steps)
    if wedge:
        import axis
        factor = (2*math.pi)/math.sin(axis.ANGLE)
        force, pressure, viscous = [[v[0]*factor,0.,0.] for v in (force, pressure, viscous)]
        moment = [0.,0.,0.]
        history = [[r[0]*factor] for r in history]
    drag = -force[0]
    require(drag > 0, 'Drag must oppose +X motion')
    spread = (max(r[0] for r in history)-min(r[0] for r in history))/drag
    require(spread <= .02, 'Drag has not settled to 2% peak-to-peak over the last 30 iterations')
    coeff = drag/(.5*job['rho']*job['area']*speed**2)
    require(0 < coeff <= 10, 'Drag coefficient outside dashboard limits. Check axis and reference area')
    locations = axis.samples(job,geom) if wedge else probes(job, geom)
    wake = post/'wake'
    missing_u, missing_k, missing_omega = set(), set(), set()
    u = rows(monitor(wake, 'U'), 3*len(locations), steps, missing_u)
    k = rows(monitor(wake, 'k'), len(locations), steps, missing_k)
    omega = rows(monitor(wake, 'omega'), len(locations), steps, missing_omega)
    require(u[0] and k[0] and omega[0], 'No usable probe field. Inspect log.simpleFoam')
    require(all(0 <= a < 100*speed**2 for r in k for a in r) and
            all(0 < a < 1e12 for r in omega for a in r) and
            all(abs(a) < 10*speed for r in u for a in r), 'Unphysical wake probe samples')
    wake_spread = max((max(col)-min(col))/speed for col in zip(*u))
    require(wake_spread <= .02, 'Probe velocity spread exceeds 2% of inlet speed')
    ti_spread = max((math.sqrt(2*max(col)/3)-math.sqrt(2*min(col)/3))/speed for col in zip(*k))
    require(ti_spread <= .02, 'Probe turbulence intensity varies by more than two percentage points')
    wall = wall_units(post, steps)
    missing = {i//3 for i in missing_u} | missing_k | missing_omega
    if missing:
        names = [f'wake[{i}]' for i in range(19)] + list(job['coupling'])
        if wedge:
            names.extend('disk'+str(i) for i in range(len(axis.RADII)))
        affected = ', '.join(names[i] for i in sorted(missing))
        raise RegridRequired('missing_probe', f'{speed:g} m/s: unsampled points {affected} '
                             '(-1e300 throughout solve). Inspect probe placement and mesh')
    stats = []
    for i, (x, y, z) in enumerate(locations):
        velocity = [fmean(r[3*i+d] for r in u) for d in range(3)]
        if wedge:
            rad = math.hypot(y,z)
            vr = velocity[1]/rad if rad else 0
            velocity = [velocity[0],vr*y,vr*z]
        tke = fmean(r[i] for r in k)
        stats.append({'x': x, 'y': y, 'z': z, 'u': velocity, 'k': tke,
                      'omega': fmean(r[i] for r in omega), 'deficit': 1+velocity[0]/speed,
                      'turbulenceIntensity': math.sqrt(2*tke/3)/speed})
    quality.update({'converged': True, 'window': WINDOW, 'relativeDragSpan': spread,
                    'maxProbeVelocitySpan': wake_spread, 'maxIntensitySpan': ti_spread, 'yPlus': wall,
                    'meanYPlusIn30To300': 30 <= wall['mean'] <= 300})
    extra = {'diskProbes':stats[36:]} if wedge else {}
    return {**extra, 'speed': speed, 'dragN': drag, 'cd': coeff, 'forceN': force,
            'pressureForceN': pressure, 'viscousForceN': viscous, 'momentNm': moment,
            'iterations': steps, 'reynolds': speed*job['length']/job['nu'],
            'quality': quality, 'wakeDeficit': stats[0]['deficit'],
            'turbulenceIntensity': stats[0]['turbulenceIntensity'], 'probes': stats[:19],
            'localProbes': dict(zip(job['coupling'], stats[19:]))}


def dump(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8')


def compare(previous, current):
    """Maximum differences over matched speeds and all affected stations."""
    require([r['speed'] for r in previous] == [r['speed'] for r in current],
            'Speed sweep changed between meshes')
    changes = []
    for a, b in zip(previous, current):
        require(len(a['probes']) == len(b['probes']) == 19 and
                a['localProbes'].keys() == b['localProbes'].keys(), 'Probe set changed between meshes')
        wake = list(zip(a['probes'], b['probes']))
        near = [(a['localProbes'][key], b['localProbes'][key]) for key in a['localProbes']]
        if 'diskProbes' in a or 'diskProbes' in b:
            require(len(a.get('diskProbes',[])) == len(b.get('diskProbes',[])) == 12, 'Missing annular samples')
            near.extend(zip(a['diskProbes'],b['diskProbes']))
        for p, q in wake+near:
            require(all(p[k] == q[k] for k in ('x', 'y', 'z')), 'Station changed between meshes')
        changes.append({
            'speed': b['speed'],
            'maxDragChange': abs(b['dragN']-a['dragN'])/b['dragN'],
            'maxWakeChange': max(abs(q['deficit']-p['deficit']) for p, q in wake),
            'maxTIChange': max(abs(q['turbulenceIntensity']-p['turbulenceIntensity']) for p, q in wake+near),
            'maxLocalChange': max(math.dist(q['u'], p['u'])/b['speed'] for p, q in near)
        })
    return {key: max(c[key] for c in changes) for key in LIMITS}, changes


def surface_resolution(log,mesh):
    """Check final layer statistics and achieved cell levels, not just requested settings."""
    blocks=log.split('Cells per refinement level:')
    require(len(blocks)>1,'snappyHexMesh did not report final refinement counts')
    rows=[]
    for line in blocks[-1].strip().splitlines():
        m=re.fullmatch(r'\s*(\d+)\s+(\d+)\s*',line)
        if not m:break
        rows.append(tuple(map(int,m.groups())))
    require(rows and sum(count for level,count in rows)==mesh['cells'],'Final refinement counts disagree with checkMesh')
    achieved=max(level for level,count in rows if count)
    mesh['highestReportedLevel']=achieved
    mesh['levelCounts']=dict(rows)
    layers=re.findall(r'(?m)^\s*hull\s+(\d+)\s+(\d+)\s+([\d.]+)\s+\S+\s+([\d.]+)\s*$',log)
    if layers:
        faces,goal,avg,pct=layers[-1]
        mesh.update(meanLayers=float(avg),targetLayers=int(goal),thicknessPercent=float(pct))
    if achieved<mesh['surfaceLevel']:
        raise RegridRequired('underresolved_surface',f"Highest level {achieved} below requested surface level {mesh['surfaceLevel']}")
    if not layers or float(avg)<.5*int(goal):
        raise RegridRequired('layer_coverage','Missing or insufficient mean layer coverage on hull')


def solve_level(root, job, geom, blob, mode, version, args):
    steps = args.iterations
    print('Mesh level '+mode, flush=True)
    mesh_case = root/'mesh'
    import axis
    shape = args.axis_fit
    if shape:
        # Retain the exact input STL for surface checks. The smooth profile
        # defines a different discretisation, reported explicitly in the result.
        axis.prepare(mesh_case,job,geom,job['speeds'][0],steps,'arcs' in shape)
        stl=mesh_case/'constant/triSurface/hull.stl'
        stl.parent.mkdir(parents=True,exist_ok=True)
        stl.write_bytes(blob)
        mesh=axis.mesh(mesh_case,job,shape,mode)
    else:
        mesh = write_mesh(mesh_case, job, blob, geom, steps, mode)
    flows = []
    for i, speed in enumerate(job['speeds']):
        case = root/f'speed-{i+1:02d}'
        if shape:axis.prepare(case,job,geom,speed,steps,'arcs' in shape)
        else:write_flow(case,job,geom,speed,steps)
        flows.append((case, speed))
    if args.prepare:
        print(f'Prepared {len(flows)} cases in {root}. No utilities or solver were run. No results.')
        return mesh, []
    surface = launch(mesh_case, 'surfaceCheck', '-checkSelfIntersection', 'constant/triSurface/hull.stl')
    require('Surface is closed' in surface and 'Surface is not self-intersecting' in surface,
            'OpenFOAM did not confirm a closed, intersection-free hull. Inspect log.surfaceCheck')
    if not shape:
        launch(mesh_case, 'blockMesh')
        snappy=launch(mesh_case, 'snappyHexMesh', '-overwrite')
    check = launch(mesh_case, 'checkMesh')
    mesh_dir = mesh_case/'constant/polyMesh'
    mesh.update(check_mesh(check, (mesh_dir/'boundary').read_text()))
    if not shape and snappy:surface_resolution(snappy,mesh)
    require(mesh['cells'] <= mesh['cellLimit'], 'Final mesh exceeds the cell limit for '+mode)
    runs, rejected = [], []
    for case, speed in flows:
        shutil.copytree(mesh_dir, case/'constant/polyMesh')
        if shape:
            launch(case,'potentialFoam','-initialiseUBCs','-noFunctionObjects')
        log = launch(case, 'simpleFoam')
        try:
            result = analyse(case, job, geom, speed, steps, log, version, bool(shape),mesh['cells'])
        except RegridRequired as error:
            # Check all remaining speeds. A residual, force or other hard failure
            # on any speed must override a missing-station retry.
            rejected.append(str(error))
            continue
        if shape and 'arcs' in shape and not result['quality']['meanYPlusIn30To300']:
            print('Caution: ring-grid mean y+ outside the 30–300 diagnostic band.')
        elif shape and 'arcs' not in shape and result['quality']['yPlus']['mean']>2:
            print('Caution: mean wall y+ above 2 in the wall-resolved mesh.')
        elif not shape and not result['quality']['meanYPlusIn30To300']:
            print('Caution: mean wall y+ outside 30 to 300. Inspect resolution and wall treatment.')
        print(f"{speed:g} m/s  Cd {result['cd']:.6g}  drag {result['dragN']:.6g} N")
        runs.append(result)
    if rejected:
        raise RegridRequired('missing_probe', ' | '.join(rejected))
    return mesh, runs


def run(args):
    job, blob, geom = read_case(args.archive)
    import axis
    mesher = getattr(args,'mesher','auto')
    args.axis_fit = None if mesher == 'snappy' else (axis.fit(blob,job) or axis.ring_fit(blob,job))
    if job['coupling']['main']!=[-.53,0,0]:
        args.axis_fit=None
        require(mesher!='axisymmetric','Wedge disk sampling needs the default axial shaft station')
    require(mesher!='axisymmetric' or args.axis_fit, 'Hull does not match the supported axisymmetric profile')
    if args.iterations is None:args.iterations=1900 if args.axis_fit else 800
    print('Mesh method:', 'resolved axisymmetric wedge' if args.axis_fit else '3D snappyHexMesh')
    root = (args.out or args.archive.parent/('foam-'+job['jobId'])).resolve()
    require(not root.exists(), 'Choose a new directory with --out. Refusing to overwrite '+str(root))
    require(100 <= args.iterations <= 10000, 'Set --iterations from 100 through 10000')
    version = os.environ.get('WM_PROJECT_VERSION', '').lstrip('v')
    if not args.prepare:
        require(version in VERSIONS, 'Source the OpenFOAM.com v2606 or v2412 etc/bashrc in this shell first')
        for program in ('surfaceCheck', 'checkMesh', 'simpleFoam') + (('potentialFoam',) if args.axis_fit else ('blockMesh','snappyHexMesh')):
            require(shutil.which(program), 'Not on PATH: '+program)
        require(not re.search(r'[\s"\'();$]', str(root)), 'Use a simple Linux path such as --out ~/foam-run1')
    auto = getattr(args, 'auto_refine', False) or job.get('autoRefine', False)
    strict=getattr(args,'require_gci',False) or job.get('requireGCI',False)
    require(not strict or (args.axis_fit and not args.fine),'--require-gci needs a supported wedge starting at pilot or standard')
    auto=auto or strict
    first = 0 if job.get('requireGCI') or getattr(args, 'pilot', False) else 2 if args.fine else 1
    extended = bool(getattr(args,'until_converged',False) or job.get('extendedRefine') or (args.axis_fit and 'arcs' in args.axis_fit and auto))
    if extended:
        require(not args.fine, 'Extended refinement starts from the pilot level')
        first,auto=0,True
    plan = ('pilot', 'standard', 'fine', 'finer')[first:first+(4 if extended else 3 if auto else 1)]
    root.mkdir(parents=True)
    dump(root/'job.json', job)
    levels = []
    refinement = {'requested': auto, 'converged': None, 'levels': levels, 'limits': LIMITS}
    audit = {'jobId': job['jobId'], 'solverVersion': version if not args.prepare else None,
             'iterations': args.iterations, 'plan': plan, 'refinement': refinement,
             'rejectedAttempts': []}

    def record(status):
        audit['status'] = status
        audit['strictRequested'] = strict
        audit['pairPassed'] = refinement.get('converged')
        audit['uncertaintyPassed'] = (all(v['pass'] for v in refinement['dragGCI'])
            if refinement.get('dragGCI') else None)
        audit['failuresBySpeed'] = []
        if levels:
            for idx, row in enumerate(levels[-1].get('bySpeed', [])):
                issues = [key for key,limit in LIMITS.items() if row[key]>limit]
                if strict and refinement.get('dragGCI'):
                    estimate=refinement['dragGCI'][idx]
                    if estimate['fineGCI'] is None:issues.append('unresolvedDragOrder')
                    elif not estimate['pass']:issues.append('dragGCI')
                if issues:
                    audit['failuresBySpeed'].append({'speed': row['speed'],'checks':issues})
        tmp = root/'refinement.tmp'
        dump(tmp, audit)
        tmp.replace(root/'refinement.json')

    previous = None
    try:
        for index, mode in enumerate(plan):
            audit['current'] = mode
            record('preparing' if args.prepare else 'running')
            work = root/mode if index else root
            try:
                mesh, runs = solve_level(work, job, geom, blob, mode, version, args)
            except RegridRequired as error:
                previous = None
                retry = auto and not args.prepare and len(plan)-index-1 >= (3 if strict else 2)
                if retry and levels:
                    audit.setdefault('discardedLevels',[]).extend(levels)
                    levels.clear()
                    refinement.pop('dragGCI',None)
                audit['rejectedAttempts'].append({
                    'attempt': index+1, 'resolution': mode, 'kind': error.kind,
                    'reason': str(error), 'retryNext': plan[index+1] if retry else None})
                if auto:
                    refinement['converged'] = False
                record('rejected')
                if not retry:
                    if auto:
                        raise ValueError(f"{error}. Insufficient grids left for {'three' if strict else 'two'} consecutive "
                                         'successful levels. See refinement.json') from error
                    raise
                print(f'Rejected {mode}: {error}. Retrying on {plan[index+1]} grid.', flush=True)
                continue
            if args.prepare:
                continue
            summary = {'resolution': mode, 'cells': mesh['cells'],
                       'targetSurfaceCell': mesh['targetSurfaceCell'],
                       'speeds': [r['speed'] for r in runs], 'dragN': [r['dragN'] for r in runs],
                       **dict.fromkeys(LIMITS)}
            if previous is not None:
                require(mesh['cells'] > levels[-1]['cells'], 'Refinement did not increase cell count')
                changes, details = compare(previous, runs)
                summary.update(changes, bySpeed=details)
                refinement['converged'] = all(changes[k] <= LIMITS[k] for k in LIMITS)
                print(f'Grid differences {changes}', flush=True)
            levels.append(summary)
            record('level-complete')
            if args.axis_fit and len(levels)>=3:
                refinement['dragGCI']=axis.drag_gci(levels[-3:])
                record('level-complete')
            # A passing first triplet can reverse on the confirmation grid.
            if refinement['converged'] and (not strict or (index==len(plan)-1 and len(levels)>=3 and all(v['pass'] for v in refinement['dragGCI']))):
                break
            previous = runs
        if args.prepare:
            record('prepared')
            return
        if strict:
            require(len(levels)>=3 and all(x['pass'] for x in refinement['dragGCI']),
                    'Three-grid drag GCI exceeds 5% or cannot be estimated. See refinement.json')
        require(not auto or refinement['converged'],
                'Mesh differences exceed limits at the refinement cap. Inspect refinement.json and logs')
    except (Exception, KeyboardInterrupt) as error:
        audit['error'] = str(error) or 'Interrupted'
        record('failed')
        raise
    physics = {key: job[key] for key in ('rho', 'nu', 'area', 'length', 'diameter')}
    inlet=job.get('environment',{})
    if inlet:physics['environment']=inlet
    physics.update({'inletIntensity': inlet.get('inletIntensity',.01), 'mixingLength': inlet.get('lengthScaleM',.07*job['diameter']),
                    'flowDirection': [-1, 0, 0], 'momentOrigin': [0, 0, 0]})
    output = {'schema': 'flusim.foam.results.v1', 'jobId': job['jobId'], 'status': 'accepted',
              'stlSha256': job['stlSha256'], 'geometry': geom, 'physics': physics, 'mesh': mesh,
              'solver': {'name': 'simpleFoam', 'distribution': 'OpenFOAM.com', 'version': version,
                         'model': 'kOmegaSST', 'mode': 'steady RANS, fixed hull'},
              'coupling': job['coupling'], 'refinement': refinement, 'runs': runs}
    if args.axis_fit:
        output['diskRadii'] = axis.RADII
    temp = root/'results.tmp'
    dump(temp, output)
    temp.replace(root/'results.json')
    record('accepted')
    print('All runs passed numerical screening. Check mesh sensitivity before use.')
    print(root/'results.json')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='Flusim case ZIP')
    parser.add_argument('--out', type=Path, help='new directory, default foam-<jobId> beside archive')
    parser.add_argument('--iterations', type=int, help='SIMPLE iterations per speed, default 1900 for wedge and 800 for 3D')
    parser.add_argument('--until-converged',action='store_true',help='Compare up to four successive levels. With --require-gci, test the last three resolutions.')
    parser.add_argument('--mesher',choices=['auto','axisymmetric','snappy'],default='auto',help='Select mesh family. Auto requires circular rings and smooth rounded caps for the wedge.')
    start = parser.add_mutually_exclusive_group()
    start.add_argument('--fine', action='store_true', help='start at 1.5x base resolution per axis')
    start.add_argument('--pilot', action='store_true', help='coarse test mesh, same numerical gates')
    parser.add_argument('--require-gci',action='store_true',help='Require three wedge grids and a finite drag GCI at most 5%% at every speed')
    parser.add_argument('--auto-refine', action='store_true', help='compare up to three successively finer grids')
    parser.add_argument('--prepare', action='store_true', help='write inputs only, no OpenFOAM needed')
    try:
        run(parser.parse_args())
    except (ValueError, OSError, BadZipFile, RuntimeError, OverflowError, EOFError, zlib.error) as err:
        print('Stopped. '+str(err), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
