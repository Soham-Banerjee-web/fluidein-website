"""Measure gaps between swept, closed STL components without running OpenFOAM."""
import argparse
import csv
import math
from pathlib import Path
import re
import struct
import tempfile
from zipfile import BadZipFile, ZipFile

import sweep
from sweep_geometry import HINGES, cross

LEVELS = ('pilot', 'standard', 'fine', 'finer')
CONTACT_M = 1e-9
MAX_FACES = 50000
MAX_POSES = 12


class Unresolved(Exception):
    """No clearance claim is allowed after a budget or geometry failure."""


class Budget:
    def __init__(self, limit):
        self.remaining = limit

    def spend(self, count=1):
        self.remaining -= count
        if self.remaining < 0:
            raise Unresolved('intersection search budget exhausted')


def sub(a, b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])


def dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]


def at(p, u, t):
    return (p[0]+t*u[0], p[1]+t*u[1], p[2]+t*u[2])


def bounds(points):
    axes = list(zip(*points))
    return tuple(map(min, axes)), tuple(map(max, axes))


def box_distance2(a, b):
    lo, hi = a.box
    start, end = b.box
    return sum(max(0., start[k]-hi[k], lo[k]-end[k])**2 for k in range(3))


class Triangle:
    __slots__ = ('xyz', 'edges', 'normal', 'n2', 'box')

    def __init__(self, a, b, c):
        self.xyz = (a, b, c)
        self.edges = ((a, b, sub(b, a)), (b, c, sub(c, b)), (c, a, sub(a, c)))
        self.normal = cross(sub(b, a), sub(c, a))
        self.n2 = dot(self.normal, self.normal)
        if not math.isfinite(self.n2) or self.n2 <= 0:
            raise Unresolved('degenerate or non-finite triangle')
        self.box = bounds(self.xyz)

    def inside_projection(self, point, margin=0.):
        # The normal displacement cancels in each oriented edge test.
        return all(dot(cross(u, sub(point, p)), self.normal) >= margin*self.n2
                   for p, _, u in self.edges)

    def closest(self, point):
        if self.inside_projection(point):
            h = dot(self.normal, sub(point, self.xyz[0]))
            return h*h/self.n2, at(point, self.normal, -h/self.n2)
        best, witness = math.inf, None
        for p, _, u in self.edges:
            t = min(1., max(0., dot(u, sub(point, p))/dot(u, u)))
            target = at(p, u, t)
            diff = sub(point, target)
            d2 = dot(diff, diff)
            if d2 < best:
                best, witness = d2, target
        return best, witness

    def point_distance2(self, point):
        return self.closest(point)[0]

    def pierced_by(self, other):
        """Interior edge/face crossing. Boundary contact is screened separately."""
        distances = [dot(sub(p, self.xyz[0]), self.normal) for p in other.xyz]
        tol = CONTACT_M * math.sqrt(self.n2)
        if min(distances) >= -tol or max(distances) <= tol:
            return None
        for i, (p, _, u) in enumerate(other.edges):
            a, b = distances[i], distances[(i+1) % 3]
            if min(a, b) < -tol and max(a, b) > tol:
                point = at(p, u, a/(a-b))
                if self.inside_projection(point, margin=1e-12):
                    return point
        return None


def triangle_points(a, b):
    intersection = a.pierced_by(b) or b.pierced_by(a)
    if intersection is not None:
        return 0., True, intersection, intersection
    # Point-to-triangle distances cover endpoint projections and parallel edges.
    best, left, right = math.inf, None, None
    for p in a.xyz:
        d2, q = b.closest(p)
        if d2 < best:
            best, left, right = d2, p, q
    for q in b.xyz:
        d2, p = a.closest(q)
        if d2 < best:
            best, left, right = d2, p, q
    for p, _, u in a.edges:
        for q, _, v in b.edges:
            n = cross(u, v)
            denom = dot(n, n)
            if denom == 0:
                continue
            # Interior line extrema are relevant only on both finite edges.
            r = sub(q, p)
            s, t = dot(cross(r, v), n), dot(cross(r, u), n)
            if 0 <= s <= denom and 0 <= t <= denom:
                d2 = dot(r, n)**2/denom
                if d2 < best:
                    best, left, right = d2, at(p, u, s/denom), at(q, v, t/denom)
    return best, False, left, right


def triangle_distance2(a, b):
    return triangle_points(a, b)[:2]


class Node:
    __slots__ = ('box', 'faces', 'children', 'size')

    def __init__(self, faces):
        if not faces:
            raise Unresolved('empty surface')
        self.size = len(faces)
        self.box = bounds(p for f in faces for p in f.box)
        self.children = ()
        self.faces = ()
        if self.size <= 5:
            self.faces = faces
        else:
            lo, hi = self.box
            k = max(range(3), key=lambda i: hi[i] - lo[i])
            ordered = sorted(faces, key=lambda f: f.box[0][k] + f.box[1][k])
            mid = self.size // 2
            self.children = Node(ordered[:mid]), Node(ordered[mid:])


class Solid:
    """Each surface must be a single closed consistently oriented component."""
    def __init__(self, faces):
        if len(faces) > MAX_FACES:
            raise Unresolved('triangle limit exceeded')
        self.faces = faces
        self.root = Node(faces)

    @classmethod
    def stl(cls, blob):
        return cls([Triangle(x[3:6], x[6:9], x[9:12])
                    for x in struct.iter_unpack('<12fH', memoryview(blob)[84:])])

    def contains(self, p, budget):
        lo, hi = self.root.box
        if any(not lo[i] <= p[i] <= hi[i] for i in range(3)):
            return False
        budget.spend(len(self.faces))
        # Solid-angle winding avoids ray/edge coincidence. A disjoint pair of
        # connected shells has a constant inside/outside classification.
        def angle(face):
            a, b, c = [sub(v, p) for v in face.xyz]
            x, y, z = map(lambda v: math.hypot(*v), (a, b, c))
            return 2*math.atan2(dot(a, cross(b, c)),
                                x*y*z + dot(a, b)*z + dot(b, c)*x + dot(c, a)*y)
        winding = abs(math.fsum(map(angle, self.faces)))/(4*math.pi)
        if winding < 1e-6:
            return False
        if abs(winding-1) < 1e-6:
            return True
        raise Unresolved('ambiguous shell winding')


def nearest_points(a, b, budget):
    """Return state, surface distance, gap and witness points on a and b in metres."""
    best, left, right = math.inf, None, None
    stack = [(a.root, b.root)]
    while stack:
        budget.spend()
        u, v = stack.pop()
        if box_distance2(u, v) > max(best, CONTACT_M**2):
            continue
        if u.children or v.children:
            if not v.children or (u.children and u.size >= v.size):
                pairs = [(left, v) for left in u.children]
            else:
                pairs = [(u, right) for right in v.children]
            stack.extend(sorted(pairs, key=lambda pair: box_distance2(*pair), reverse=True))
            continue
        for x in u.faces:
            for y in v.faces:
                budget.spend()
                if box_distance2(x, y) > max(best, CONTACT_M**2):
                    continue
                d2, crossing, p, q = triangle_points(x, y)
                if crossing:
                    return 'crossing', 0., 0., p, q
                if d2 < best:
                    best, left, right = d2, p, q
    distance = math.sqrt(best)
    if not math.isclose(distance, math.dist(left, right), abs_tol=1e-10, rel_tol=1e-9):
        raise Unresolved('ill-conditioned closest points')
    if distance <= CONTACT_M:
        return 'contact', distance, 0., left, right
    if a.contains(b.faces[0].xyz[0], budget):
        return 'contains', distance, 0., left, right
    if b.contains(a.faces[0].xyz[0], budget):
        return 'inside', distance, 0., left, right
    return 'clear', distance, distance, left, right


def clearance(a, b, budget):
    return nearest_points(a, b, budget)[:3]


def spacing(case, mesh):
    """Independently read block extent, base cells and wall levels."""
    block = (case / 'system/blockMeshDict').read_text()
    snappy = (case / 'system/snappyHexMeshDict').read_text()
    match = re.search(r'vertices\s*\((.*?)\)\s*;', block, re.S)
    divisions = re.search(r'hex\s*\([^)]+\)\s*\(([\d ]+)\)\s*simpleGrading\s*\(1 1 1\)', block)
    if not match or not divisions or not re.search(r'\bscale\s+1;', block):
        raise Unresolved('unexpected background mesh dictionary')
    lo, hi = bounds(tuple(map(float, p.split())) for p in re.findall(r'\(([^()]+)\)', match[1]))
    base = [(y-x)/int(n) for x, y, n in zip(lo, hi, divisions[1].split())]
    if len(base) != 3 or not all(math.isclose(x, base[0], rel_tol=1e-8) for x in base):
        raise Unresolved('background spacing is not isotropic')
    out = {}
    for patch, target in mesh['patchTargets'].items():
        level = re.search(r'\b' + re.escape(patch) + r'\s*\{\s*level\s*\((\d+)\s+(\d+)\)', snappy)
        if not level or not int(level[1]) == int(level[2]) == target['level']:
            raise Unresolved('wall refinement mismatch for ' + patch)
        cell = base[0] / 2**int(level[1])
        if not math.isclose(cell, target['cell'], rel_tol=1e-8):
            raise Unresolved('inconsistent target size for ' + patch)
        out[patch.removeprefix('part_')] = target['cell']
    return out


def distances(solids, fins, budget):
    pairs = {}
    for fin in fins:
        for other in solids:
            if fin == other or (fin, other) in pairs:
                continue
            state, surface, gap, p, q = nearest_points(solids[fin], solids[other], budget)
            reverse = {'contains': 'inside', 'inside': 'contains'}.get(state, state)
            pairs[fin, other] = state, surface, gap, p, q
            pairs[other, fin] = reverse, surface, gap, q, p
    return pairs


def poses(study, matched_trim):
    conditions = list(study['conditions'])
    controls = set(HINGES.values())
    if matched_trim:
        for row in study['conditions']:
            neutral = dict(row, **dict.fromkeys(controls, 0))
            if neutral not in conditions:
                conditions.append(neutral)
    if len(conditions) > MAX_POSES:
        raise Unresolved('pose limit exceeded')
    for i, row in enumerate(conditions, 1):
        active = any(row[k] for k in controls)
        name = 'deflected' if active else ('trim' if row['alphaDeg'] or row['betaDeg'] else 'straight')
        yield i, name, row


def report(archive, matched_trim=False, limit=500000):
    # Reject excessive geometry before allocating the validation or BVH arrays.
    if not 1 <= limit <= 2000000:
        raise Unresolved('budget must be between 1 and 2000000')
    if archive.stat().st_size > 32*1024**2:
        raise Unresolved('archive size limit exceeded')
    with ZipFile(archive) as z:
        if sum(max(0, f.file_size-84) for f in z.infolist() if f.filename.endswith('.stl')) > MAX_FACES*50:
            raise Unresolved('triangle limit exceeded')
    job, study, blobs, geom = sweep.read_sweep(archive)
    budget = Budget(limit)
    fins = [name for name in blobs if name in HINGES]
    if not fins:
        raise Unresolved('no moving components')
    thin = {}
    for part in fins:
        # The original part's bounding directions rotate with it. This estimate
        # is invariant to deflection and the orientation of the incoming stream.
        lo, hi = bounds(row[i:i+3] for row in struct.iter_unpack('<12fH', memoryview(blobs[part])[84:])
                        for i in (3,6,9))
        thin[part] = min(sub(hi, lo))
    records = []
    for index, name, row in poses(study, matched_trim):
        hashes = None
        for mode in LEVELS:
            with tempfile.TemporaryDirectory() as tmp:
                case = Path(tmp)
                meta = sweep.prepare(case, job, study, blobs, geom, row, mode, 1450)
                cell = spacing(case, meta['mesh'])
                tri = case / 'constant/triSurface'
                binary = {p.removeprefix('part_'): (tri / (p+'.stl')).read_bytes() for p in meta['patches']}
                digests = {k: sweep.digest(v) for k, v in binary.items()}
                if hashes is None:
                    hashes = digests
                    solids = {k: Solid.stl(v) for k, v in binary.items()}
                    pairs = distances(solids, fins, budget)
                elif hashes != digests:
                    raise Unresolved('geometry differs between grids')
            for fin in fins:
                peers = {k: pairs[fin, k] for k in binary if k != fin}
                nearest = min(peers, key=lambda p: (peers[p][2], peers[p][1]))
                state, surface, gap, part_xyz, peer_xyz = peers[nearest]
                next_fin = min((p for p in fins if p != fin), key=lambda p: peers[p][2], default=None)
                records.append(dict(pose=index, case=name, grid=mode, part=fin, state=state, closest_part=nearest,
                                    gap_mm=1000*gap, surface_mm=1000*surface, hull_gap_mm=1000*peers['hull'][2],
                                    nearest_fin=next_fin, fin_gap_mm=1000*peers[next_fin][2] if next_fin else None,
                                    spacing_mm=1000*cell[fin], hull_spacing_mm=1000*cell['hull'],
                                    nominal_cells=gap/cell[fin], coarse_side_cells=gap/max(cell[fin], cell[nearest]),
                                    thin_mm=1000*thin[fin], thin_cells=thin[fin]/cell[fin],
                                    **{'part_'+k+'_m': x for k, x in zip('xyz', part_xyz)},
                                    **{'peer_'+k+'_m': x for k, x in zip('xyz', peer_xyz)},
                                    **{k+'_gap_mm': 1000*peers[k][2] if k in peers else None for k in binary if k!='hull'},
                                    **{k+'_state': peers[k][0] if k in peers else None for k in binary}, **row))
    return records


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--matched-trim', action='store_true', help='add zero controls at each distinct operating point')
    parser.add_argument('--budget', type=int, default=500000, help='node, candidate and containment tests across poses')
    opts = parser.parse_args(argv)
    if opts.out.resolve() == opts.archive.resolve():
        parser.error('Output would overwrite the input archive')
    try:
        records = report(opts.archive, opts.matched_trim, opts.budget)
    except (Unresolved, ValueError, BadZipFile, OSError) as exc:
        records = [dict(state='unresolved', reason=str(exc))]
    with opts.out.open('w', newline='', encoding='utf-8') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    if records[0]['state'] == 'unresolved':
        print('Unresolved.', records[0]['reason'])
        return 2
    print(len(records), 'geometry checks saved in', opts.out)
    return 0 if all(r['state'] == 'clear' for r in records) else 1


if __name__ == '__main__':
    raise SystemExit(main())
