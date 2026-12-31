"""Prism-stack design and achieved wall-resolution checks for OpenCFD sweep cases.

Call apply() after geometry and optional gap refinement, before meshing.
The plan alone never establishes wall resolution. See WALL13.md.
"""
from itertools import combinations
import math
from pathlib import Path
import re

import clearance
from foamcase import require, scalar
import run


def _finite(x):
    return type(x) in (float, int) and math.isfinite(x)


def _clearances(case, mesh):
    """Reuse the local-box search and check all untested solid pairs."""
    targets = mesh['patchTargets']
    sizes = {p: t['cell'] for p, t in targets.items()}
    gaps = {p: math.inf for p in targets}
    seen = set()

    def include(a, b, d, h=None):
        pair = frozenset((a, b))
        require(len(pair) == 2 and pair <= targets.keys() and pair not in seen,
                'Invalid or duplicate gap pair')
        require(_finite(d) and d > clearance.CONTACT_M, 'No fluid clearance for '+a+' / '+b)
        seen.add(pair)
        for p in pair:
            gaps[p] = min(gaps[p], d)
            if h is not None:
                require(_finite(h) and h > 0, 'Invalid local cell spacing')
                sizes[p] = min(sizes[p], h)

    for q in mesh.get('gapStudy', {}).get('checks', []):
        include(*q['parts'], q['clearanceM'], q.get('cell'))
    solids = {}
    budget = clearance.Budget(500000)
    try:
        for a, b in combinations(targets, 2):
            if frozenset((a, b)) in seen:
                continue
            for p in (a, b):
                if p not in solids:
                    blob = (case/'constant/triSurface'/(p+'.stl')).read_bytes()
                    solids[p] = clearance.Solid.stl(blob)
            state, _, gap, *_ = clearance.nearest_points(solids[a], solids[b], budget)
            require(state == 'clear', f'{a} / {b} {state}. Inspect geometry before extrusion')
            include(a, b, gap)
    except clearance.Unresolved as exc:
        raise ValueError('Unresolved layer clearance. '+str(exc)) from exc
    return gaps, sizes


def _plan(case, mesh, job, row, target, layers, growth):
    require(_finite(target) and (.2 <= target <= 1.5 or 30 <= target <= 150),
            'Use resolved y+ 0.2–1.5 or log-law y+ 30–150')
    resolved = target < 2
    minimum = 8 if resolved else 3
    require(type(layers) is int and minimum <= layers <= 24, f'Choose {minimum} to 24 layers')
    require(_finite(growth) and 1 <= growth <= 1.3, 'Choose expansion ratio from 1 to 1.3')
    nu, speed, length = job['nu'], row['speed'], job['length']
    require(all(_finite(x) and x > 0 for x in (nu, speed, length)), 'Invalid flow conditions')
    re_l = speed*length/nu
    # ITTC-1957 smooth-hull estimate for sizing only. Use centre distance h/2.
    require(re_l >= 10000, 'Low Reynolds number outside this turbulent sizing estimate')
    cf = .075/(math.log10(re_l)-2)**2
    u_tau = speed * math.sqrt(.5*cf)
    first = 2*nu*target/u_tau
    # snappy scales mergeTolerance by the outer domain diagonal, not hull length.
    # Keep the merge distance below 1/20 of a nominal first layer.
    diagonal = length*math.hypot(9, 4, 4)
    merging = min(1e-6, first/(20*diagonal))
    require(merging >= 1e-10, 'First prism too thin for configured mesh precision')
    gaps, sizes = _clearances(case, mesh)
    patches = {}
    for p in mesh['patchTargets']:
        # Reserve at least half the measured passage for the core. Shed outer
        # layers before changing wall treatment or moving the first cell.
        for n in range(layers, minimum-1, -1):
            last = first*growth**(n-1)
            stack = first*sum(growth**i for i in range(n))
            if stack <= .25*gaps[p] and last <= .85*sizes[p]:
                break
        else:
            raise ValueError(f'{p} cannot fit {minimum} prisms at target y+ {target:g}. '
                             'Review the gap, growth ratio and wall treatment')
        patches[p] = dict(layers=n, firstLayerM=first, lastLayerM=last, stackM=stack,
                          estimatedYPlus=first*u_tau/(2*nu), localCellM=sizes[p],
                          minimumGapM=gaps[p] if math.isfinite(gaps[p]) else None)
    return dict(wallMode='resolved' if resolved else 'log-law', targetYPlus=target,
                requestedLayers=layers, growth=growth, speed=speed, nu=nu, Re=re_l,
                frictionVelocity=u_tau, firstLayerM=first, patches=patches,
                mergeTolerance=merging, mergeDistanceM=merging*diagonal)


def _settings(plan):
    patches = plan['patches']
    rows = '\n'.join(f"        {p} {{ nSurfaceLayers {q['layers']}; "
                     f"minThickness {scalar(.1*q['stackM'])}; }}" for p, q in patches.items())
    return f"""addLayersControls
{{
    relativeSizes false;
    layers
    {{
{rows}
    }}
    expansionRatio {scalar(plan['growth'])};
    firstLayerThickness {scalar(plan['firstLayerM'])};
    minThickness {scalar(.1*patches['hull']['stackM'])};
    nGrow 0;
    featureAngle 65;
    nRelaxIter 8;
    nSmoothSurfaceNormals 3;
    nSmoothNormals 5;
    nSmoothThickness 15;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.50;
    minMedialAxisAngle 90;
    nBufferCellsNoExtrude 1;
    nLayerIter 80;
}}
writeFlags (layerSets layerFields);
"""


def apply(case, meta, job, row, *, target_yplus=1.0, layers=14, growth=1.2):
    """Modify a fresh v1.2 sweep geometry in place, returning its wall plan."""
    case = Path(case)
    mesh = meta['mesh']
    require('wallPlan13' not in mesh and not (case/'constant/polyMesh').exists(),
            'Start from a fresh unmeshed sweep case')
    patches = mesh['patchTargets']
    require('hull' in patches and set(patches) == set(meta['patches']) and
            all(re.fullmatch(r'[a-z][a-z0-9_]*', p) for p in patches), 'Unexpected wall patches')
    path = case/'system/snappyHexMeshDict'
    template = path.read_text()
    require(template.count('addLayersControls') == template.count('meshQualityControls') == 1
            and 'addLayers true;' in template and 'writeFlags' not in template,
            'Unexpected snappyHexMesh template')
    plan = _plan(case, mesh, job, row, target_yplus, layers, growth)
    begin, end = template.index('addLayersControls'), template.index('meshQualityControls')
    require(begin < end and template[begin:end].count('nSurfaceLayers') == len(patches),
            'Unexpected prism template')
    require(template.count('mergeTolerance 1e-6;') == 1, 'Unexpected mesh merge tolerance')
    text = template[:begin]+_settings(plan)+template[end:]
    updates = {path: text.replace('mergeTolerance 1e-6;',
                                  'mergeTolerance '+scalar(plan['mergeTolerance'])+';')}
    # Replace patch types only on the walls of the Flusim sweep.
    for field, old, low in [('k', 'kqRWallFunction', 'kLowReWallFunction'),
                            ('nut', 'nutkWallFunction', 'nutLowReWallFunction'),
                            ('omega', 'omegaWallFunction', 'omegaWallFunction')]:
        path = case/'0'/field
        text = path.read_text()
        for p in patches:
            token = f'    {p} {{ type {old};'
            require(text.count(token) == 1, f'Incompatible {field} wall condition on {p}')
            if plan['wallMode'] == 'resolved':
                text = text.replace(token, f'    {p} {{ type {low};')
        updates[path] = text
    for path, text in updates.items():
        path.write_bytes(text.encode('ascii'))
    mesh['layerPlan'] = dict(speed=plan['speed'], Re=plan['Re'], frictionVelocity=plan['frictionVelocity'],
                             thickness=plan['firstLayerM'], targetYPlus=target_yplus,
                             estimatedYPlus=plan['patches']['hull']['estimatedYPlus'])
    mesh['wallPlan13'] = plan
    return plan


def _layers(mesh, rows):
    """Cross-check snappy's actual count, mean thickness and percentage."""
    plan = mesh['wallPlan13']['patches']
    require(set(rows) == set(plan) == set(mesh['patchFaces']) == set(mesh['patchTargets']),
            'Missing or unexpected patch in final layer table')
    for p, q in plan.items():
        rec = rows[p]
        n, h, pc = rec['meanLayers'], rec['meanThicknessM'], rec['thicknessPercent']
        require(rec['reportedFaces'] == mesh['patchFaces'][p] >= 20, 'Wall face mismatch on '+p)
        require(rec['targetLayers'] == q['layers'] and .8*q['layers'] <= n <= q['layers'],
                'Insufficient or inconsistent layer count on '+p)
        require(75 <= pc <= 115 and abs(100*h/q['stackM']-pc) <= 3,
                'Insufficient or inconsistent prism thickness on '+p)


def check_attainment(log, mesh):
    """Use after sweep.mesh_quality. No v1.2 three-prism assumption is retained."""
    mesh.pop('patchLayers', None)
    require('FOAM FATAL' not in log and re.search(r'(?m)^\s*End\s*$', log),
            'Incomplete snappyHexMesh log')
    run.surface_resolution(log, mesh)
    # A truncated final table may not borrow a missing row from a previous table.
    names = mesh['patchTargets']
    tables = []
    group = {}
    for line in log.splitlines():
        bits = line.split()
        if len(bits) == 6 and bits[0] in names:
            p, faces, goal, avg, thick, pct = bits
            if not (faces.isdigit() and goal.isdigit()):
                continue
            require(p not in group, 'Duplicate layer row for '+p)
            group[p] = dict(reportedFaces=int(faces), targetLayers=int(goal), meanLayers=float(avg),
                            meanThicknessM=float(thick), thicknessPercent=float(pct))
        elif group:
            tables.append(group)
            group = {}
    require(tables, 'Missing snappyHexMesh layer statistics')
    rows = tables[-1]
    _layers(mesh, rows)
    # Retain v1.2 global refinement and actuator-zone sanity checks. Level totals
    # are not a measure of local gap occupancy.
    levels = mesh['levelCounts']
    for p, target in names.items():
        count = sum(n for level, n in levels.items() if level >= target['level'])
        require(count >= mesh['patchFaces'][p]/4, 'Insufficient surface refinement on '+p)
    if 'diskTarget' in mesh:
        d = mesh['diskTarget']
        count = sum(n for level, n in levels.items() if level >= d['level'])
        require(count >= .5*d['expectedCells'], 'Insufficient actuator-zone refinement')
    mesh['patchLayers'] = rows
    return rows


def _evaluate(mesh, windows, strict):
    plan = mesh.get('wallPlan13')
    require(plan and plan['wallMode'] in ('resolved', 'log-law'), 'Missing v1.3 wall design')
    require(mesh.get('patchLayers'), 'Missing achieved prism evidence')
    _layers(mesh, mesh['patchLayers'])
    resolved = plan['wallMode'] == 'resolved'
    issues = []
    summary = {}
    for p, stats in windows.items():
        low, high = min(q['min'] for q in stats), max(q['max'] for q in stats)
        lo, hi = min(q['mean'] for q in stats), max(q['mean'] for q in stats)
        if resolved and (hi > 2 or high > 5):
            issues.append(f'{p} resolved y+ exceeds 2 mean or 5 local maximum')
        if not resolved and (lo < 30 or hi > 300 or high > 300):
            issues.append(f'{p} log-law y+ mean outside 30–300 or peak above 300')
        summary[p] = dict(min=low, max=high, minMean=lo, maxMean=hi)
    if strict:
        require(not issues, ' | '.join(issues))
    return dict(passed=not issues, wallMode=plan['wallMode'], issues=issues, patches=summary)


def _validate(names, stats, require_positive=True):
    require(set(stats) == set(names) and names, 'Missing or unexpected y+ patches')
    for p, q in stats.items():
        require(isinstance(q, dict) and all(_finite(q.get(k)) for k in ('min','mean','max'))
                and 0 <= q['min'] <= q['mean'] <= q['max'] and (not require_positive or q['mean'] > 0),
                'Invalid wall statistics on '+p)


def audit(mesh, wall_stats, *, strict=True):
    """Evaluate one measured sample from sweep.check_wall."""
    _validate(mesh['patchTargets'], wall_stats)
    return _evaluate(mesh, {p:[q] for p,q in wall_stats.items()}, strict)


def audit_history(mesh, yplus_path, *, start, end, times=None, stride=1, strict=True):
    """Check all measured samples in [start, end], including local peaks.

    Supply the positive solver step times (including spin-up) to detect dropped
    monitor samples with adaptive deltaT. No interpolation of missing records.
    """
    require(_finite(start) and _finite(end) and 0 <= start < end, 'Invalid wall audit window')
    require(type(stride) is int and stride >= 1, 'Invalid wall monitor stride')
    names = mesh['patchTargets']
    samples = {}
    last = -1
    with Path(yplus_path).open() as source:
        for line in source:
            if not line.strip() or line.lstrip().startswith('#'):
                continue
            cells = line.split()
            require(len(cells) == 5, 'Malformed yPlus.dat row')
            t, p = float(cells[0]), cells[1]
            require(math.isfinite(t) and t >= last, 'Nonmonotone wall timestamps')
            last = t
            q = samples.setdefault(t, {})
            require(p not in q, 'Duplicate y+ record on '+p)
            q[p] = dict(zip(('min','max','mean'), map(float, cells[2:])))
    for q in samples.values():
        _validate(names, q, require_positive=False)
    selected = [t for t in samples if start <= t <= end]
    if times is not None:
        clock = list(times)
        require(clock and all(_finite(t) and t >= 0 for t in clock)
                and all(a < b for a,b in zip(clock, clock[1:])), 'Invalid solver timestamps')
        if clock[0] == 0:
            clock = clock[1:]
        near = lambda a,b: math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-12)
        require(clock and (clock[-1] >= end or near(clock[-1],end)), 'Incomplete solver clock')
        expected = [t for t in clock[stride-1::stride] if start <= t <= end]
        selected = [t for t in samples if t > 0 and expected and
                    ((start <= t <= end) or near(t,expected[0]) or near(t,expected[-1]))]
        require(len(expected) == len(selected) and all(near(a,b) for a,b in zip(selected, expected)),
                'Missing or mismatched y+ monitor timestamps')
    else:
        require(stride == 1 and samples and min(samples) <= start and max(samples) >= end,
                'Supply solver timestamps to check sampled wall coverage')
    require(len(selected) >= 2, 'Too few y+ observations')
    for t in selected:
        _validate(names, samples[t])
    windows = {p:[samples[t][p] for t in selected] for p in names}
    report = _evaluate(mesh, windows, strict)
    report.update(samples=len(selected), firstTime=selected[0], lastTime=selected[-1],
                  clockChecked=times is not None, stride=stride)
    return report
