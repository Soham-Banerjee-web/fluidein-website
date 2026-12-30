"""Trusted geometry and dictionary generation for sparse OpenCFD sweeps."""
import hashlib
import json
import math
import re
import struct
from zipfile import ZipFile, ZIP_DEFLATED, ZIP_STORED

from foamcase import environment, geometry, require, scalar, unique, vector, write, write_flow, write_mesh


FIELDS = ('speed', 'alphaDeg', 'betaDeg', 'rudderDeg', 'elevatorDeg', 'aileronDeg', 'rpm')
HINGES = {'rudder': 'rudderDeg', 'elevator': 'elevatorDeg',
          'aileron_port': 'aileronDeg', 'aileron_starboard': 'aileronDeg'}
ROLES = set(HINGES) | {'main', 'port', 'starboard', 'bow', 'stern', 'fore', 'aft', 'roll'}
MAX_ROWS = 128
STL_LIMIT = 84 + 240000*50


def digest(data):
    return hashlib.sha256(data).hexdigest()


def num(value, low, high):
    return type(value) in (float, int) and low <= value <= high


def triple(point):
    return type(point) is list and len(point) == 3 and all(num(v, -50, 50) for v in point)


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def transform(matrix, xyz):
    return tuple(dot(row, xyz) for row in matrix)


def transpose(matrix):
    return tuple(zip(*matrix))


def wind_matrix(condition):
    """Body FLU -> solver. Maps vehicle velocity in body axes onto solver +X."""
    a, b = map(math.radians, (condition['alphaDeg'], condition['betaDeg']))
    sa, ca, sb, cb = math.sin(a), math.cos(a), math.sin(b), math.cos(b)
    return ((ca*cb, -sb, -sa*cb), (ca*sb, cb, -sa*sb), (sa, 0, ca))


def hinge(part, row):
    if not part or part['name'] not in HINGES:
        return lambda p: p
    theta = math.radians(row[HINGES[part['name']]])
    if not theta:
        return lambda p: p
    s, c = math.sin(theta), math.cos(theta)
    pivot = part['pivot']
    k = tuple(v/math.hypot(*part['axis']) for v in part['axis'])

    def rotate(p):
        arm = tuple(x-y for x, y in zip(p, pivot))
        off = cross(k, arm)
        normal = dot(k, arm)*(1-c)
        return tuple(pivot[i]+c*arm[i]+s*off[i]+normal*k[i] for i in range(3))
    return rotate


def rewrite(blob, move):
    """Rebuild a metric binary STL and normals. Welded input remains welded."""
    count = struct.unpack_from('<I', blob, 80)[0]
    data = bytearray(len(blob))
    struct.pack_into('<80sI', data, 0, b'Flusim SI wind axes', count)
    lo, hi, cache = [math.inf]*3, [-math.inf]*3, {}
    for j, row in enumerate(struct.iter_unpack('<12fH', memoryview(blob)[84:])):
        face = []
        for i in (3, 6, 9):
            p = row[i:i+3]
            if p not in cache:
                out = struct.unpack('<3f', struct.pack('<3f', *move(p)))
                for d, x in enumerate(out):
                    lo[d], hi[d] = min(lo[d], x), max(hi[d], x)
                cache[p] = out
            face.append(cache[p])
        a, b, c = face
        n = cross([b[i]-a[i] for i in range(3)], [c[i]-a[i] for i in range(3)])
        size = math.hypot(*n)
        require(size > 0 and math.isfinite(size), 'Degenerate transformed triangle')
        struct.pack_into('<12fH', data, 84+j*50, *(x/size for x in n), *a, *b, *c, 0)
    return data, lo, hi


def read_part(blob, part, length, diameter):
    name = part['name']
    require(part.get('stlSha256') == digest(blob), 'Part SHA-256 mismatch: '+name)
    require(84 <= len(blob) <= STL_LIMIT and len(blob) == 84+50*struct.unpack_from('<I', blob, 80)[0]
            and len(blob) >= 284, 'Invalid binary STL: '+name)
    _, lo, hi = rewrite(blob, lambda p: p)
    limits = (.85*length, 2*diameter, 2*diameter)
    require(all(abs(v) <= lim+1e-6 for point in [lo, hi] for v, lim in zip(point, limits)),
            'Part exceeds mounting envelope: '+name)
    # Validate winding, edges and connectedness in a translated COPY. Preserve
    # original shared coordinates when rotating and exporting the part itself.
    center = tuple((x+y)/2 for x, y in zip(lo, hi))
    centered, _, _ = rewrite(blob, lambda p: [a-b for a, b in zip(p, center)])
    geometry(centered)
    if name in HINGES:
        axis, pivot = part.get('axis'), part.get('pivot')
        require(triple(axis) and math.hypot(*axis) > 1e-9, 'Invalid hinge axis: '+name)
        require(triple(pivot) and all(abs(v) <= lim+1e-6 for v, lim in zip(pivot, limits)),
                'Invalid hinge pivot: '+name)


def read_sweep(path):
    require(path.stat().st_size <= 32*1024**2, 'Archive exceeds 32 MiB')
    with ZipFile(path) as archive:
        names = archive.namelist()
        require({'hull.stl','job.json','sweep.json'} <= set(names) and
                len(names) == len(set(names)) <= len(ROLES)+3, 'Missing or duplicate ZIP entries')
        for item in archive.infolist():
            limit = STL_LIMIT if item.filename.endswith('.stl') else 262144
            require(not item.flag_bits & 1 and item.file_size <= limit
                    and item.compress_type in (ZIP_STORED, ZIP_DEFLATED), 'Unsupported ZIP entry')
        require(sum(i.file_size for i in archive.infolist()) <= 25*1024**2, 'Unpacked case too large')
        job, sweep = [json.loads(archive.read(n).decode('utf-8'), object_pairs_hook=unique)
                      for n in ('job.json', 'sweep.json')]
        require(type(job) is dict and job.get('schema') == 'flusim.foam.job.v1'
                and type(job.get('jobId')) is str and re.fullmatch('[0-9a-f]{16}', job['jobId']),
                'Invalid job manifest or ID')
        require(job.get('autoRefine', False) is False, 'Use separate standard and fine sweeps for mesh comparison')
        require(type(sweep) is dict and sweep.get('schema') == 'flusim.foam.sweep.v1',
                'Invalid sweep manifest')
        for key, a, b in (('length', .49999, 6.00001), ('diameter', .07999, 1.00001),
                          ('rho', 800, 1300), ('nu', 1e-7, 2e-5), ('area', .001, 1)):
            require(num(job.get(key), a, b), 'Invalid '+key)
        # Omission means a manual fluid. An explicit null is malformed and must
        # fail here, before any point directories or solver inputs are created.
        environment(job)
        length, d = job['length'], job['diameter']
        blobs = {'hull':archive.read('hull.stl')}
        require(job.get('stlSha256') == digest(blobs['hull']), 'Hull SHA-256 mismatch')
        geom = geometry(blobs['hull'])
        x, y, z = [b-a for a, b in zip(geom['min'], geom['max'])]
        require(abs(x-length) < 1e-5 and abs(max(y,z)-d) < 1e-5 and length+1e-5 >= 2*d
                and math.isclose(job['area'], math.pi*d*d/4, rel_tol=1e-5), 'Hull dimensions disagree')
        parts = sweep.get('parts', [])
        require(type(parts) is list and len(parts) <= len(ROLES), 'Invalid parts array')
        for part in parts:
            require(type(part) is dict and type(part.get('name')) is str and part['name'] in ROLES
                    and part['name'] not in blobs, 'Unknown or repeated part role')
            name = part['name']
            part_path = 'parts/'+name+'.stl'
            require(part_path in names, 'Missing '+part_path)
            blobs[name] = archive.read(part_path)
            read_part(blobs[name], part, length, d)
        require(len(names) == 3+len(parts), 'Unexpected archive entry')
    prop = sweep.get('propeller')
    if prop is not None:
        require(type(prop) is dict and triple(prop.get('center'))
                and num(prop.get('diameter'), .02, d) and num(prop.get('kt'), .01, 1),
                'Invalid actuator disk dimensions or thrust coefficient')
        x, y, z = prop['center']
        require(-.85*length <= x <= -.52*length and max(abs(y),abs(z)) <= d,
                'Actuator disk must be aft of stern')
    rows = sweep.get('conditions')
    require(type(rows) is list and 1 <= len(rows) <= MAX_ROWS, 'Expected 1 to 128 conditions')
    limits = ((.01,25), (-30,30), (-30,30), (-45,45), (-45,45), (-45,45), (0,12000))
    available = {v for k, v in HINGES.items() if k in blobs}
    seen = set()
    for i, row in enumerate(rows):
        require(type(row) is dict and set(row) == set(FIELDS)
                and all(num(row[k], *bounds) for k, bounds in zip(FIELDS, limits)),
                f'Invalid values or missing fields in condition {i+1}')
        require(all(not row[k] or k in available for k in set(HINGES.values())),
                'Nonzero control without matching moving part')
        require(not row['rpm'] or prop is not None, 'Nonzero RPM requires a disk specification')
        if prop is not None:
            disk_coefficient(prop, row, job)
        key = tuple(row[k] for k in FIELDS)
        require(key not in seen, f'Duplicate condition {i+1}')
        seen.add(key)
    require(type(job.get('speeds')) is list and all(num(u, .01, 25) for u in job['speeds'])
            and job['speeds'] == sorted({r['speed'] for r in rows}), 'Job and sweep speeds disagree')
    # Reject non-standard JSON constants even in optional provenance fields.
    json.dumps([job, sweep], allow_nan=False)
    return job, sweep, blobs, geom


def disk_coefficient(prop, row, job):
    """Axial advance ratio, optional linear Kt table and empirical Re correction."""
    curve = prop.get('ktCurve')
    exponent = prop.get('reynoldsExponent', 0)
    require(num(exponent, -1, 1), 'Invalid Reynolds exponent')
    if exponent:
        require(num(prop.get('refNu'), 1e-7, 2e-5) and num(job.get('nu'), 1e-7, 2e-5),
                'Supply reference and fluid kinematic viscosity in m2/s')
    if curve is not None:
        require(type(curve) is list and 2 <= len(curve) <= 128, 'Expected 2 to 128 Kt rows')
        for i, item in enumerate(curve):
            require(type(item) is list and len(item) == 2 and num(item[0], 0, 20)
                    and num(item[1], .0001, 1), 'Invalid advance ratio or Kt')
            if i:
                require(item[0] > curve[i-1][0] and item[1] <= curve[i-1][1],
                        'J must increase and Kt must not increase')
            else:
                require(item[0] == 0 and abs(item[1]-prop['kt']) < 1e-9,
                        'First point must be J=0 at the static Kt')
    kt = prop['kt']
    if not row['rpm']:
        return None, kt
    axial = row.get('speed', 0)*math.cos(math.radians(row.get('alphaDeg', 0)))*math.cos(math.radians(row.get('betaDeg', 0)))
    advance = axial/(row['rpm']/60*prop['diameter'])
    if curve is not None:
        require(0 <= advance <= curve[-1][0],
                f'Advance ratio J={advance:g} outside the supplied Kt range [0,{curve[-1][0]}]')
        for (a, x), (b, y) in zip(curve, curve[1:]):
            if advance <= b:
                kt = x+(y-x)*(advance-a)/(b-a)
                break
    if exponent:
        # At the same shaft speed and diameter Re / Re_ref = nu_ref / nu.
        kt *= (prop['refNu']/job['nu'])**exponent
    require(num(kt, .0001, 1), 'Corrected disk Kt outside supported range')
    return advance, kt


def disk_source(case, prop, row, matrix, job, meta, boxes):
    """Absolute momentum source on fluid, incompressible kinematic units."""
    d, center, L = prop['diameter'], prop['center'], job['length']
    t = min(.25*d, 1.6*(-.5*L-center[0]))
    require(t > 0, 'Disk intersects hull envelope')
    volume = math.pi*d*d*t/4
    r = d/2
    def ends(half):
        return [transform(matrix, (center[0]+offset, *center[1:])) for offset in (-half, half)]
    p, q = ends(t/2)
    a, b = ends(.7*d)
    # Keep the octree level fixed across the sweep's background meshes.
    # This prevents a finer background from silently coarsening the disk.
    size0 = meta['targetSurfaceCell']*2**meta['surfaceLevel']
    level = max(meta['surfaceLevel']+1, math.ceil(math.log2((L/5) / min(d/16, t/4))))
    require(level <= 9, 'Disk too small for supported mesh. Use a larger disk or finer starting grid')
    # Reject any part whose body-aligned box enters the disk envelope.
    for name, (low, high) in boxes.items():
        if high[0] < center[0]-t/2 or low[0] > center[0]+t/2:
            continue
        gap = math.hypot(*(max(0,low[i]-center[i],center[i]-high[i]) for i in (1,2)))
        require(gap > r, name+' overlaps disk envelope. Remove solid rotor or adjust disk')
    advance, kt = disk_coefficient(prop, row, job)
    thrust = kt*job['rho']*(row['rpm']/60)**2*d**4
    su = transform(matrix, (-thrust/job['rho'], 0, 0))
    write(case/'system/topoSetDict', f"""
actions
(
    {{
        name diskCells;
        type cellSet;
        action new;
        source cylinderToCell;
        point1 {vector(p)};
        point2 {vector(q)};
        radius {scalar(r)};
    }}
);
""")
    write(case/'constant/fvOptions', f"""
diskMomentum
{{
    type vectorSemiImplicitSource;
    active yes;
    selectionMode cellSet;
    cellSet diskCells;
    volumeMode absolute;
    injectionRateSuSp
    {{
        U ({vector(su)} 0);
    }}
}}
""")
    disk = {'thickness':t, 'targetVolume':volume, 'level':level, 'thrustN':thrust,
            'targetCell':size0/2**level,
            'advanceRatio':advance, 'effectiveKt':kt,
            'kinematicSource':su}
    return disk, f"""
    diskZone
    {{
        type searchableCylinder;
        point1 {vector(a)};
        point2 {vector(b)};
        radius {scalar(.8*d)};
    }}
""", f'        diskZone {{ mode inside; levels ((1e15 {level})); }}\n'


def replace(text, marker, value):
    require(text.count(marker) == 1, 'Incompatible case template: '+marker)
    return text.replace(marker, value)


def prepare(case, job, sweep, blobs, geom, row, mode, steps):
    """Create one self-contained angle-specific mesh and steady-flow case."""
    parts = {p['name']:p for p in sweep.get('parts', [])}
    matrix = wind_matrix(row)
    max_y, max_z = 0, 0
    length, diameter = job['length'], job['diameter']
    stern = -.5*length
    tri = case/'constant/triSurface'
    boxes = {}
    patches = ['hull']
    combined = bytearray(84)
    extra_geometry, extra_regions, extra_surfaces, extra_layers = '', '', '', ''
    targets = {}
    for name, blob in blobs.items():
        turn = hinge(parts.get(name), row)
        if name != 'hull':
            body, low, high = rewrite(blob, turn)
            boxes[name] = (low, high)
        else:
            body = blob
        data, low, high = rewrite(body, lambda p: transform(matrix, p))
        require(max(abs(v) for v in low+high) < 1.7*length,
                'Deflection puts geometry too close to outer boundary')
        stern = min(stern, low[0])
        max_y = max(max_y, abs(low[1]), abs(high[1]))
        max_z = max(max_z, abs(low[2]), abs(high[2]))
        if name == 'hull':
            meta = write_mesh(case, job, data, geom, steps, mode, assembly=True)
            base = meta['surfaceLevel']
            meta['surfaceLevel'] += 1
            meta['targetSurfaceCell'] *= .5
            targets['hull'] = {'level':base+1, 'cell':meta['targetSurfaceCell']}
            # Resolve the boundary and a collar without refining the entire
            # wake box to the near-wall spacing.
            extra_regions += ('        hull { mode distance; levels (('
                              +scalar(2.5*meta['targetSurfaceCell'])+' '+str(base+1)+')); }\n')
        else:
            patch = 'part_'+name
            patches.append(patch)
            (tri/(patch+'.stl')).write_bytes(data)
            # A distance band follows both sides of a rotated appendage,
            # including its tip and leading/trailing edges.
            level = meta['surfaceLevel']+1
            cell = meta['targetSurfaceCell']/2
            targets[patch] = {'level':level,'cell':cell}
            extra_regions += (f'        {patch} {{ mode distance; levels (('
                              +scalar(2.5*cell)+' '+str(level)+') ('
                              +scalar(6*cell)+' '+str(level-1)+')); }\n')
            extra_geometry += f'    {patch}.stl {{ type triSurfaceMesh; name {patch}; }}\n'
            extra_surfaces += f'        {patch} {{ level ({level} {level}); patchInfo {{ type wall; }} }}\n'
            extra_layers += f' {patch} {{ nSurfaceLayers 3; }}'
        combined.extend(data[84:])
    if parts:
        struct.pack_into('<80sI', combined, 0, b'Flusim assembly check', (len(combined)-84)//50)
        (tri/'assembly.stl').write_bytes(combined)
    disk = None
    if row['rpm']:
        disk, zone, region = disk_source(case, sweep['propeller'], row, matrix, job, meta, boxes)
        extra_geometry += zone
        extra_regions += region
        stern = min(stern, transform(matrix, sweep['propeller']['center'])[0]-sweep['propeller']['diameter'])
        meta['diskTarget']={'level':disk['level'],'cell':disk['targetCell'],
                            'expectedCells':disk['targetVolume']/disk['targetCell']**3}
    meta['patchTargets'] = targets
    path = case/'system/snappyHexMeshDict'
    text = path.read_text()
    text = replace(text, f'hull {{ level ({base} {base});',
                   f'hull {{ level ({base+1} {base+1});')
    text = replace(text, '    wakeBox\n', extra_geometry+'    wakeBox\n')
    text = replace(text, '        wakeBox { mode', extra_regions+'        wakeBox { mode')
    text = replace(text, '        hull { level', extra_surfaces+'        hull { level')
    text = replace(text, 'layers { hull { nSurfaceLayers 3; } }',
                   'layers { hull { nSurfaceLayers 3; }'+extra_layers+' }')
    path.write_bytes(text.encode('ascii'))
    write_flow(case, job, geom, row['speed'], steps)
    # Generating these one-case dictionaries in the same folder keeps each
    # point inspectable. run.py and foamcase.py remain unchanged.
    for field in ('U','p','nut','k','omega'):
        path = case/'0'/field
        text = path.read_text()
        line = next(s for s in text.splitlines() if s.strip().startswith('hull {'))
        text = replace(text, line, '\n'.join(line.replace('hull', p) for p in patches))
        path.write_bytes(text.encode('ascii'))
    # Monitor wake stability in the wind frame, clear of all deflected solids.
    points = [(stern-f*length, 0, 0) for f in (.2, .4, .6, .8, 1, 1.5, 2)]
    for f in (-1,-.5,-.25,.25,.5,1):
        points.extend([(stern-length, f*diameter, 0), (stern-length, 0, f*diameter)])
    path = case/'system/controlDict'
    text = replace(path.read_text(), 'patches (hull);', 'patches ('+' '.join(patches)+');')
    text, count = re.subn(r'probeLocations\s*\(.*?\n\s*\);',
                          'probeLocations\n        (\n        '+'\n        '.join(map(vector, points))+
                          '\n        );', text, flags=re.S)
    require(count == 1, 'Missing wake probe dictionary')
    path.write_bytes(text.encode('ascii'))
    return {'mesh':meta, 'bodyToWind':matrix, 'patches':patches, 'disk':disk,
            'wakePositions':points, 'windEnvelope':{'halfY':max_y,'halfZ':max_z}}
