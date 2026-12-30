#!/usr/bin/env python3
"""Serial 3D OpenFOAM response database builder. Executes local binaries only."""
import argparse
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import zlib
from zipfile import BadZipFile

import run
from foamcase import require
from sweep_geometry import (digest, prepare as prepare_geometry, read_sweep, transpose, transform,
                            MAX_ROWS, HINGES, cross, dot)


DEFAULT_MOMENTUM = 'bounded Gauss linearUpwind grad(U)'
UPWIND_MOMENTUM = 'bounded Gauss upwind'
STEADY_REL = .02
STEADY_ABS = {'forceN':.002, 'momentNm':.0002}  # N and N m, engineering defaults


def steady_issues(name, loads):
    """Test each FLU component against its own mean, including near zero."""
    failures = []
    for field, atol in STEADY_ABS.items():
        values, spans = loads.get(field), loads.get(field+'Span')
        require(all(type(x) in (list,tuple) and len(x)==3 and
                    all(type(v) in (float,int) and math.isfinite(v) for v in x) for x in (values,spans))
                and min(spans)>=0, 'Missing or invalid component history on '+name)
        for axis, value, span in zip('xyz',values,spans):
            cap = atol+STEADY_REL*abs(value)
            if span > cap:
                failures.append(f'{name} {field}.{axis} span {span:.6g} exceeds {cap:.6g}')
    return failures


def hinge_loads(loads, pivot, axis):
    """Project the moment about a hinge line in the same body frame as the loads."""
    k = tuple(v/math.hypot(*axis) for v in axis)
    def torque(f,m):
        offset = cross(pivot,f)
        return dot(k,tuple(moment-shift for moment,shift in zip(m,offset)))
    return dict(hingeMomentNm=torque(loads['forceN'],loads['momentNm']),
                pressureHingeMomentNm=torque(loads['pressureForceN'],loads['pressureMomentNm']),
                viscousHingeMomentNm=torque(loads['viscousForceN'],loads['viscousMomentNm']))


def prepare(case, job, study, blobs, geom, row, mode, steps):
    """Retain the aggregate monitor and instrument every solid separately."""
    meta = prepare_geometry(case, job, study, blobs, geom, row, mode, steps)
    path = case/'system/controlDict'
    text = path.read_text()
    first = text.index('    hullForces')
    last = text.index('    }', first)+5
    stanza = text[first:last]
    patches = 'patches ('+' '.join(meta['patches'])+');'
    require(stanza.count(patches)==1, 'Unexpected aggregate load monitor template')
    monitors = {p:'loads_'+p for p in meta['patches']}
    extra = ''.join('\n'+stanza.replace('hullForces',name).replace(patches,'patches ('+p+');')
                    for p,name in monitors.items())
    path.write_bytes((text[:last]+extra+text[last:]).encode('ascii'))
    meta['loadMonitors'] = monitors
    meta['hinges'] = {'part_'+p['name']:{'pivot':p['pivot'],'axis':p['axis']}
                      for p in study.get('parts',[]) if p['name'] in HINGES}
    return meta


def solid_loads(folder, steps, back):
    """Return total, pressure and viscous loads in FLU about the common origin."""
    loads = {}
    for file, suffix in [('force.dat','ForceN'),('moment.dat','MomentNm')]:
        (total, pressure, viscous), rows = run.load_vectors(run.monitor(folder,file),steps)
        key = suffix[0].lower()+suffix[1:]
        loads[key] = transform(back,total)
        loads['pressure'+suffix] = transform(back,pressure)
        loads['viscous'+suffix] = transform(back,viscous)
        history = [transform(back,r[:3]) for r in rows]
        loads[key+'Span'] = [max(arr)-min(arr) for arr in zip(*history)]
    return loads


def read_patch_loads(post, steps, meta, back, total):
    names = meta.get('loadMonitors')
    if not names:
        # v1.1 cases recorded the combined wall only.
        return {}
    require(names=={p:'loads_'+p for p in meta['patches']}, 'Invalid patch monitor map')
    loads = {p:solid_loads(post/name,steps,back) for p,name in names.items()}
    for key,expected in total.items():
        if key.endswith('Span'):
            continue
        for i,ref in enumerate(expected):
            components = [value[key][i] for value in loads.values()]
            require(abs(math.fsum(components)-ref)<=1e-5*max(1,math.fsum(map(abs,components))),
                    'Patch sum mismatch for '+key+' axis '+str(i))
    for name,geometry in meta.get('hinges',{}).items():
        loads[name].update(hinge_loads(loads[name],**geometry))
    return loads


def save(path, data):
    tmp = path.with_suffix('.tmp')
    run.dump(tmp, data)
    tmp.replace(path)


def execute(case, timeout, name, *args):
    log = case/('log.'+name)
    print(f'{case.name}  {name}', flush=True)
    with log.open('xb') as stream:
        done = subprocess.run([name, *args], stdin=subprocess.DEVNULL, stdout=stream,
                              stderr=subprocess.STDOUT, cwd=case, timeout=timeout, check=False)
    text = log.read_text(errors='replace')
    require(done.returncode == 0 and re.search(r'(?m)^\s*End\s*$', text)
            and 'FOAM FATAL' not in text, f'{name} failed. Inspect {log}')
    return text


def mesh_quality(log, boundary, meta):
    mesh = {**meta['mesh'], **run.check_mesh(log, boundary)}
    require(mesh['cells'] <= mesh['cellLimit'], 'Final mesh exceeds cell cap')
    faces = {'hull':mesh['hullFaces']}
    for name in meta['patches'][1:]:
        block = re.search(r'\b'+name+r'\s*\{([^}]+)\}', boundary)
        require(block and re.search(r'\btype\s+wall\s*;', block[1]), 'Missing wall patch '+name)
        count = int(run.read_number(block[1], r'\bnFaces\s+(\d+)', name+' face count'))
        require(count >= 20, f'{name} has only {count} wall faces. Resolve it on a finer mesh')
        faces[name] = count
    mesh['patchFaces'] = faces
    return mesh


def check_attainment(log, mesh):
    """Screen the final mesh, including every moving and fixed appendage."""
    run.surface_resolution(log, mesh)
    levels = mesh['levelCounts']
    layers = {}
    for patch,target in mesh['patchTargets'].items():
        # The last table reports actual mean coverage and physical thickness.
        # Earlier tables can report requested levels only.
        pattern = (r'(?m)^[ \t]*'+re.escape(patch)+r'[ \t]+(\d+)[ \t]+(\d+)'
                   r'[ \t]+('+run.NUM+r')[ \t]+('+run.NUM+r')[ \t]+('+run.NUM+r')[ \t]*$')
        hits = re.findall(pattern,log)
        require(hits,'Missing final layer coverage for '+patch)
        faces,goal,avg,thickness,pct = map(float,hits[-1])
        require(faces>=20 and goal==3 and .5*goal<=avg<=goal and thickness>0
                and math.isfinite(thickness) and 50<=pct<=150,
                'Insufficient layer count or thickness on '+patch)
        n = sum(count for level,count in levels.items() if level>=target['level'])
        require(n>=mesh['patchFaces'][patch]/4,
                f"{patch} requested level {target['level']} has too few cells. Check snappyHexMesh limits")
        layers[patch]=dict(reportedFaces=int(faces),targetLayers=int(goal),meanLayers=avg,
                           meanThicknessM=thickness,thicknessPercent=pct)
    if 'diskTarget' in mesh:
        d=mesh['diskTarget']
        cells=sum(count for level,count in levels.items() if level>=d['level'])
        require(cells>=.5*d['expectedCells'],'Actuator zone did not reach its refinement target')
    mesh['patchLayers']=layers


def check_wall(post, steps, names):
    stats = {}
    path = run.monitor(post/'wall', 'yPlus.dat')
    for line in path.read_text().splitlines():
        if not line.strip() or line.lstrip().startswith('#'):
            continue
        fields = line.split()
        if float(fields[0]) != steps:
            continue
        require(len(fields) == 5, 'Malformed final yPlus record')
        name = fields[1]
        require(name not in stats, 'Duplicate y+ record for '+name)
        low, high, mean = map(float, fields[2:])
        require(0 <= low <= mean <= high < 1e8 and mean > 0, 'Invalid wall statistics for '+name)
        stats[name] = {'min':low, 'max':high, 'mean':mean}
    require(set(stats) == set(names), 'Missing y+ output for one or more wall patches')
    return stats


def spread(history):
    # A conservative upper bound on the peak-to-peak vector change.
    return math.hypot(*(max(col)-min(col) for col in zip(*(v[:3] for v in history))))


def analyse(case, job, row, meta, mesh, log, steps, version):
    quality = run.solver_quality(log, steps, version)
    post = case/'postProcessing'
    files = post/'hullForces'
    (fw, pressure, viscous), forces = run.load_vectors(run.monitor(files,'force.dat'), steps)
    (mw, mp, mv), moments = run.load_vectors(run.monitor(files,'moment.dat'), steps)
    size = math.hypot(*fw)
    require(size > 0 and (fw[0] < 0 or row['rpm'] > 0), 'Missing load or unpowered negative resistance')
    relative_f = spread(forces)/size
    relative_m = spread(moments)/(size*job['length'])
    require(relative_f <= .02 and relative_m <= .02, 'Forces or moments unsettled. Increase iterations')
    disk = meta['disk']
    thrust = 0
    if disk:
        match = re.search(r'-\s*selected\s+(\d+)\s+cell(?:\(s\)|s)?\s+with volume\s+('+run.NUM+')', log)
        require(match and 'diskMomentum' in log and 'diskCells' in log
                and not re.search(r'diskMomentum.*(?:never used|not used)', log, re.I),
                'Missing actuator source or disk-cell selection in solver log')
        count, volume = int(match[1]), float(match[2])
        require(count >= 20 and .65 <= volume/disk['targetVolume'] <= 1.35,
                'Unresolved disk. Use a finer mesh or inspect cylinder selection')
        quality.update(diskCells=count, diskVolume=volume, targetDiskVolume=disk['targetVolume'])
        quality['diskCountFraction']=count/mesh['diskTarget']['expectedCells']
        thrust = disk['thrustN']
    load_limit = 1000*(.5*job['rho']*job['area']*row['speed']**2+thrust)
    require(size <= load_limit and math.hypot(*mw) <= load_limit*job['length'],
            'Load exceeds supported database envelope')
    n = len(meta['wakePositions'])
    wake = post/'wake'
    u = run.rows(run.monitor(wake, 'U'), 3*n, steps)
    k = run.rows(run.monitor(wake, 'k'), n, steps)
    omega = run.rows(run.monitor(wake, 'omega'), n, steps)
    speed = row['speed']
    scale = speed
    if disk:
        area = disk['targetVolume']/disk['thickness']
        scale += math.sqrt(2*thrust/(job['rho']*area))
    require(all(abs(a) < 10*scale for r in u for a in r)
            and all(0 <= a < 100*scale**2 for r in k for a in r)
            and all(0 < a < 1e12 for r in omega for a in r), 'Unphysical wake sample')
    wake_span = max((max(v)-min(v))/speed for v in zip(*u))
    ti_span = max((math.sqrt(2*max(v)/3)-math.sqrt(2*min(v)/3))/speed for v in zip(*k))
    require(max(wake_span, ti_span) <= .02, 'Wake probes have not settled')
    walls = check_wall(post, steps, meta['patches'])
    quality.update(converged=True, relativeForceSpan=relative_f, relativeMomentSpan=relative_m,
                   window=run.WINDOW, maxProbeVelocitySpan=wake_span, maxIntensitySpan=ti_span,
                   yPlus=walls, meanYPlusIn30To300=all(30 <= q['mean'] <= 300 for q in walls.values()))
    back = transpose(meta['bodyToWind'])
    f, fp, fv = (transform(back, a) for a in (fw, pressure, viscous))
    require(all(abs(p+v-total) <= 1e-5*max(1,abs(total)) for p,v,total in zip(fp,fv,f)),
            'Pressure and viscous components differ from the combined force')
    total = dict(forceN=f,momentNm=transform(back,mw),pressureForceN=fp,viscousForceN=fv,
                 pressureMomentNm=transform(back,mp),viscousMomentNm=transform(back,mv))
    patch_loads = read_patch_loads(post,steps,meta,back,total)
    for field,history in [('forceN',forces),('momentNm',moments)]:
        converted = [transform(back,vector[:3]) for vector in history]
        total[field+'Span'] = [max(v)-min(v) for v in zip(*converted)]
    issues = steady_issues('combined',total)
    for name,loads in patch_loads.items():
        issues.extend(steady_issues(name,loads))
    require(not issues, 'Unsettled component loads. '+' | '.join(issues))
    quality['componentSpanLimits'] = dict(relative=STEADY_REL,absolute=STEADY_ABS)
    quality['wallWarnings'] = [f"{p} has mean y+ {s['mean']:.2f} outside 30–300"
                               for p,s in walls.items() if not 30<=s['mean']<=300]
    for warning in quality['wallWarnings']:
        print('Wall model warning. '+warning)
    return {**row, **total, 'patchLoads':patch_loads,
            'propellerThrustN':thrust, 'iterations':steps, 'quality':quality, 'mesh':mesh,
            **({'advanceRatio':disk['advanceRatio'], 'effectiveKt':disk['effectiveKt']} if disk else {})}


def solve(case, job, row, meta, steps, version, timeout):
    target = 'assembly' if len(meta['patches']) > 1 else 'hull'
    surface = execute(case, timeout, 'surfaceCheck', '-checkSelfIntersection',
                      f'constant/triSurface/{target}.stl')
    require('Surface is closed' in surface and 'Surface is not self-intersecting' in surface,
            'Overlapping or open assembly. Inspect hinge clearance and log.surfaceCheck')
    execute(case, timeout, 'blockMesh')
    snappy = execute(case, timeout, 'snappyHexMesh', '-overwrite')
    check = execute(case, timeout, 'checkMesh')
    mesh = mesh_quality(check, (case/'constant/polyMesh/boundary').read_text(), meta)
    check_attainment(snappy,mesh)
    if meta['disk']:
        execute(case, timeout, 'topoSet')
    log = execute(case, timeout, 'simpleFoam')
    return analyse(case, job, row, meta, mesh, log, steps, version)


def fingerprints(case):
    paths = [case/'point.json', case/'condition.json', case/'constant/polyMesh/boundary']
    for pattern in ('log.*','system/*','0/*','constant/triSurface/*.stl',
                    'constant/*','postProcessing/*/*/*'):
        paths.extend(sorted(p for p in case.glob(pattern) if p.is_file()))
    return {p.relative_to(case).as_posix():digest(p.read_bytes()) for p in paths}


def reuse(root, entry, row):
    name = entry.get('directory')
    require(isinstance(name, str) and re.fullmatch(r'point-\d{3}-try-\d{3}', name),
            'Invalid previous point folder')
    case = root/name
    require(case.resolve().parent == root and fingerprints(case) == entry.get('files'),
            f'Changed or incomplete evidence in {name}. Use a new --out directory')
    result = json.loads((case/'point.json').read_text())
    require(all(result.get(k) == v for k,v in row.items()) and result['quality']['converged'] is True,
            'Cached point does not match condition')
    return result


def identity(archive, mode, steps, version, preparing, momentum=DEFAULT_MOMENTUM):
    sources = {n:digest(Path(__file__).with_name(n).read_bytes()) for n in
               ('sweep.py','sweep_geometry.py','run.py','foamcase.py')}
    return {'archiveSha256':digest(archive.read_bytes()), 'sources':sources, 'resolution':mode,
            'iterations':steps, 'solverVersion':version, 'prepareOnly':preparing,
            'momentumScheme':momentum}


def batch(args):
    job, sweep, blobs, geom = read_sweep(args.archive)
    mode = 'pilot' if args.pilot else 'fine' if args.fine else 'finer' if getattr(args,'finer',False) else 'standard'
    version = os.environ.get('WM_PROJECT_VERSION', '').lstrip('v') if not args.prepare else None
    require(100 <= args.iterations <= 10000 and 1 <= args.limit <= MAX_ROWS,
            'Use 100–10000 iterations and a limit between 1 and 128')
    require(60 <= args.timeout <= 86400 and .1 <= args.min_free_gb <= 10000,
            'Timeout must be 60–86400 s per utility and free-space floor at least 0.1 GiB')
    rows = sweep['conditions']
    root = (args.out or args.archive.parent/('sweep-'+job['jobId'])).resolve()
    if not args.prepare:
        require(version in run.VERSIONS, 'Source OpenCFD OpenFOAM v2606 or v2412 etc/bashrc first')
        require(not re.search(r'[\s"\'();$]', str(root)), 'Use a Linux output path without spaces')
        tools = ['surfaceCheck','blockMesh','snappyHexMesh','checkMesh','simpleFoam']
        if any(row['rpm'] for row in rows):
            tools.append('topoSet')
        for name in tools:
            require(shutil.which(name), 'Not on PATH: '+name)
    momentum = UPWIND_MOMENTUM if getattr(args, 'upwind', False) else DEFAULT_MOMENTUM
    key = identity(args.archive, mode, args.iterations, version, args.prepare, momentum)
    audit_path = root/'audit.json'
    if args.resume:
        require(not args.prepare, 'Prepare writes input files only. For a solve choose a new output folder')
        require(audit_path.is_file() and not (root/'database.json').exists(),
                'Resume requires an incomplete solve directory')
        audit = json.loads(audit_path.read_text())
        require(audit.get('identity') == key and len(audit.get('points', [])) == len(rows),
                'Archive, solver, source code, mesh setting, momentum scheme or iteration count changed')
    else:
        require(not root.exists(), 'Choose a new --out directory or --resume an interrupted solve')
        root.mkdir(parents=True)
        save(root/'job.json', job)
        save(root/'sweep.json', sweep)
        audit = {'identity':key,'points':[{'status':'pending','attempts':[]} for _ in rows]}
    audit['status'] = 'preparing' if args.prepare else 'running'
    audit.pop('error', None)
    save(audit_path, audit)
    completed = []
    started = 0
    active = None
    try:
        for i, (entry, row) in enumerate(zip(audit['points'], rows), 1):
            if entry['status'] == 'accepted':
                completed.append(reuse(root, entry, row))
                continue
            if not args.prepare and started >= args.limit:
                audit['status'] = 'paused'
                save(audit_path, audit)
                print(f'Invocation limit reached. Continue with --resume --out {root}')
                return
            require(shutil.disk_usage(root).free >= args.min_free_gb*1024**3,
                    'Insufficient free disk space for the next condition')
            started += 1
            trial = len(entry['attempts'])+1
            require(trial <= 999, 'Too many attempts. Review the case')
            case = root/f'point-{i:03d}-try-{trial:03d}'
            case.mkdir()
            print(f'Condition {i}/{len(rows)}  {row}', flush=True)
            active = entry
            entry['status'] = 'running'
            entry['directory'] = case.name
            entry['attempts'].append({'directory':case.name, 'startedUnix':time.time()})
            save(audit_path, audit)
            meta = prepare(case, job, sweep, blobs, geom, row, mode, args.iterations)
            schemes = case/'system/fvSchemes'
            text = schemes.read_text()
            require(text.count(DEFAULT_MOMENTUM+';') == 1, 'Unexpected momentum convection template')
            if momentum == UPWIND_MOMENTUM:
                schemes.write_text(text.replace(DEFAULT_MOMENTUM+';', UPWIND_MOMENTUM+';'))
            meta['momentumScheme'] = momentum
            save(case/'condition.json', {'condition':row, **meta})
            if args.prepare:
                entry['status'] = 'prepared'
            else:
                value = solve(case, job, row, meta, args.iterations, version, args.timeout)
                save(case/'point.json', value)
                entry['files'] = fingerprints(case)
                entry['status'] = 'accepted'
                completed.append(value)
            entry['attempts'][-1].update(status=entry['status'], finishedUnix=time.time())
            active = None
            save(audit_path, audit)
        if args.prepare:
            audit['status'] = 'prepared'
            save(audit_path, audit)
            print(f'Inputs only in {root}. No mesh, flow or database has been computed.')
            return
        require(len(completed) == len(rows), 'Incomplete table')
        physics = {k:job[k] for k in ('rho','nu','area','length','diameter')}
        env = job.get('environment', {})
        physics.update(momentOrigin=[0,0,0], frame='FLU', inletIntensity=env.get('inletIntensity', .01),
                       mixingLength=env.get('lengthScaleM', .07*job['diameter']))
        if env:
            physics['environment'] = env
        output = {'schema':'flusim.foam.database.v1', 'status':'accepted', 'jobId':job['jobId'],
                  'stlSha256':job['stlSha256'], 'archiveSha256':key['archiveSha256'],
                  'solver':{'name':'simpleFoam','distribution':'OpenFOAM.com','version':version,
                            'model':'kOmegaSST','mode':'steady RANS, fixed hull',
                            'momentumScheme':momentum},
                  'physics':physics, 'parts':sweep.get('parts',[]), 'propeller':sweep.get('propeller'),
                  'loadScope':'Wetted solids only. No disk thrust reaction or shaft torque.',
                  'conditions':completed}
        save(root/'database.json', output)
        audit['status'] = 'accepted'
        save(audit_path, audit)
        print(root/'database.json')
    except (Exception, KeyboardInterrupt) as error:
        audit.update(status='failed', error=str(error) or 'Interrupted')
        if active:
            active['status'] = 'failed'
            active['attempts'][-1].update(status='failed', error=audit['error'], finishedUnix=time.time())
        save(audit_path, audit)
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--out', type=Path)
    parser.add_argument('--prepare',action='store_true',help='write all inputs without solving')
    parser.add_argument('--resume',action='store_true',help='verify earlier points and continue')
    parser.add_argument('--iterations',type=int,default=800)
    parser.add_argument('--upwind', action='store_true',
                        help='use bounded Gauss upwind for momentum convection at every point')
    parser.add_argument('--limit',type=int,default=MAX_ROWS,help='max new solves this invocation')
    parser.add_argument('--timeout',type=int,default=7200,help='seconds per external utility')
    parser.add_argument('--min-free-gb',type=float,default=1,help='free GiB before starting each point')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--pilot',action='store_true')
    group.add_argument('--fine',action='store_true')
    group.add_argument('--finer',action='store_true',help='additional high-cost grid at 12 base cells per hull length')
    try:
        batch(parser.parse_args())
    except (ValueError, OSError, RuntimeError, OverflowError, BadZipFile, EOFError,
            zlib.error, subprocess.TimeoutExpired, KeyError, TypeError) as error:
        print('Sweep stopped. '+str(error), file=sys.stderr)
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
