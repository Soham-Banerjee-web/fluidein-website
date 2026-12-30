"""OpenCFD OpenFOAM v2412/v2606 serial case writer. All dimensions are SI."""
import hashlib
import json
import math
import re
import struct
from zipfile import ZipFile


# Fixed stations in the unpowered external flow. Body axes are forward, port, up.
# Coordinates are x/L, y/D, z/D. Keep the near-stern drive stations independent
# of the centreline wake survey. Ailerons share the port/starboard fin stations.
DEFAULT_COUPLING = {
    'main': [-.53, 0, 0], 'port': [-.53, .38, 0], 'starboard': [-.53, -.38, 0],
    'rudderTop': [-.42, 0, .58], 'rudderBottom': [-.42, 0, -.58],
    'elevatorPort': [-.42, .58, 0], 'elevatorStarboard': [-.42, -.58, 0],
    'bowPort': [.39, .58, 0], 'bowStarboard': [.39, -.58, 0],
    'sternPort': [-.39, .58, 0], 'sternStarboard': [-.39, -.58, 0],
    'foreTop': [.39, 0, .58], 'foreBottom': [.39, 0, -.58],
    'aftTop': [-.39, 0, .58], 'aftBottom': [-.39, 0, -.58],
    'rollPort': [0, .58, 0], 'rollStarboard': [0, -.58, 0],
}
BASE_CELLS_PER_LENGTH = {'pilot': 5, 'standard': 6, 'fine': 9, 'finer': 12}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def unique(items):
    result = dict(items)
    require(len(result) == len(items), 'Duplicate key in job.json')
    return result


def geometry(blob):
    """Check the actual binary32 vertices, ignoring untrusted STL facet normals."""
    require(len(blob) >= 84, 'Missing STL header')
    count = struct.unpack_from('<I', blob, 80)[0]
    require(4 <= count <= 240000 and len(blob) == 84 + 50 * count,
            'Expected a binary STL with 4 to 240000 complete triangles')
    ids, edges, parent = {}, {}, list(range(count))
    volume = 0.0

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for n, row in enumerate(struct.iter_unpack('<12fH', memoryview(blob)[84:])):
        require(all(math.isfinite(x) for x in row), 'Non-finite STL value')
        a, b, c = row[3:6], row[6:9], row[9:12]
        require(max(map(abs, row[3:12])) < 10, 'Hull must be centred in metres')
        u, v, w = (b[i]-a[i] for i in range(3))
        x, y, z = (c[i]-a[i] for i in range(3))
        normal = (v*z-w*y, w*x-u*z, u*y-v*x)
        require(any(normal), 'Degenerate STL triangle')
        volume += sum(p*q for p, q in zip(a, normal))/6
        i, j, k = (ids.setdefault(point, len(ids)) for point in (a, b, c))
        for p, q in ((i, j), (j, k), (k, i)):
            key = (min(p, q), max(p, q))
            other = edges.get(key)
            if other is None:
                edges[key] = (n, p < q)
            else:
                require(other and other[1] != (p < q), 'Inconsistent winding or non-manifold edge')
                parent[root(other[0])] = root(n)
                edges[key] = False
    require(not any(edges.values()), 'Open edges in STL')
    require(all(root(i) == root(0) for i in range(count)), 'Disconnected STL shells')
    require(volume > 1e-12, 'STL needs outward-oriented triangles and positive volume')
    lo = [min(p[d] for p in ids) for d in range(3)]
    hi = [max(p[d] for p in ids) for d in range(3)]
    require(all(abs(i+j) < 1e-6 for i, j in zip(lo, hi)), 'Centre the bounding box on (0 0 0)')
    require(all(i < 0 < j for i, j in zip(lo, hi)), 'Hull must span all three axes')
    return {'triangles': count, 'volume': volume, 'min': lo, 'max': hi}


def water_properties(e):
    """EOS-80 density, hydrostatic gauge pressure and atmospheric viscosity."""
    T,S,H=e['temperatureC'],e['salinityPSU'],e['depthM']
    t=T*1.00024
    z=S**1.5
    r=(999.842594+t*(.06793952+t*(-.00909529+t*(.0001001685+t*(-1.120083e-6+t*6.536332e-9))))+
       S*(.824493+t*(-.0040899+t*(.000076438+t*(-8.2467e-7+t*5.3875e-9))))+z*(-.00572466+t*(.00010227-t*1.6546e-6))+.00048314*S*S)
    k=(19652.21+t*(148.4206+t*(-2.327105+t*(.01360477-t*.00005155288)))+
       S*(54.6746+t*(-.603459+t*(.0109987-t*.00006167)))+z*(.07944+t*(.016483-t*.00053009)))
    a=3.239908+t*(.00143713+t*(.000116092-t*5.77905e-7))+S*(.0022838+t*(-.000010981-t*1.6078e-6))+.000191075*z
    b=.0000850935+t*(-6.12293e-6+t*5.2787e-8)+S*(-9.9348e-7+t*(2.0816e-8+t*9.1697e-10))
    rho=r
    for i in range(4):
        bar=.5*(r+rho)*9.80665*H/1e5
        rho=r/(1-bar/(k+bar*(a+bar*b)))
    mu=(4.2844e-5+1/(.157*(T+64.993)**2-91.296))*(1+(1.541+.01998*T-.0000952*T*T)*S/1000+(7.974-.07561*T+.0004724*T*T)*(S/1000)**2)
    return dict(rho=rho,mu=mu,nu=mu/rho,bar=bar)

def environment(job):
    e=job.get('environment')
    if 'environment' not in job:return None
    ranges=dict(temperatureC=(0,35),salinityPSU=(0,40),depthM=(0,1000),inletIntensity=(.001,.2),lengthScaleM=(.0001,20))
    require(isinstance(e,dict) and e.keys()==ranges.keys(),'Expected five water parameters')
    for key,(lo,hi) in ranges.items():
        require(type(e[key]) in (int,float) and lo<=e[key]<=hi,'Invalid water parameter '+key)
    est=water_properties(e)
    for k in ('rho','nu'):
        require(math.isclose(est[k],job[k],rel_tol=1e-8),'Water settings disagree with '+k)
    return e

def read_case(path):
    with ZipFile(path) as archive:
        require(sorted(archive.namelist()) == ['hull.stl', 'job.json'],
                'Export a new ZIP containing exactly job.json and hull.stl')
        for name, limit in [('hull.stl', 84+50*240000), ('job.json', 65536)]:
            item = archive.getinfo(name)
            require(item.file_size <= limit and not (item.flag_bits & 1),
                    'Unsupported size or encrypted archive entry')
        job = json.loads(archive.read('job.json').decode('utf-8'), object_pairs_hook=unique)
        blob = archive.read('hull.stl')
    require(isinstance(job, dict) and job.get('schema') == 'flusim.foam.job.v1',
            'Unknown Flusim job schema')
    require(type(job.get('jobId')) is str and re.fullmatch('[a-f0-9]{16}', job['jobId']),
            'Invalid job ID')
    require(job.get('stlSha256') == hashlib.sha256(blob).hexdigest(), 'STL checksum mismatch')

    def number(x, lo, hi):
        return type(x) in (int, float) and lo <= x <= hi

    for key, lo, hi in (('length', .49999, 6.00001), ('diameter', .07999, 1.00001),
                        ('rho', 800, 1300), ('nu', 1e-7, 2e-5), ('area', .001, 1)):
        require(number(job.get(key), lo, hi), 'Invalid '+key)
    environment(job)
    speeds = job.get('speeds')
    require(type(speeds) is list and 2 <= len(speeds) <= 12
            and all(number(x, .01, 25) for x in speeds) and speeds == sorted(set(speeds)),
            'Expected 2 to 12 strictly increasing speeds between 0.01 and 25 m/s')
    require(type(job.get('extendedRefine',False)) is bool and (not job.get('extendedRefine') or job.get('autoRefine')), 'Extended refinement requires autoRefine')
    require(type(job.get('autoRefine', False)) is bool, 'autoRefine must be a boolean')
    require(type(job.get('requireGCI',False)) is bool and
            (not job.get('requireGCI') or job.get('autoRefine')), 'Strict GCI needs automatic refinement')
    overrides = job.get('coupling', {})
    require(type(overrides) is dict and overrides.keys() <= DEFAULT_COUPLING.keys(),
            'Expected a map of known coupling stations')
    job['coupling'] = {**DEFAULT_COUPLING, **overrides}
    for name, xyz in job['coupling'].items():
        require(type(xyz) is list and len(xyz) == 3 and number(xyz[0], -.65, .5)
                and all(number(v, -1.5, 1.5) for v in xyz[1:]), 'Invalid coupling station '+name)
        x, y, z = xyz
        require(x <= -.515 or max(abs(y), abs(z)) >= .54,
                'Station must be outside the hull bounding box with clearance: '+name)
    geom = geometry(blob)
    length, width, height = [h-l for h, l in zip(geom['max'], geom['min'])]
    diameter = job['diameter']
    require(abs(length-job['length']) < 1e-5 and abs(diameter-max(width, height)) < 1e-5
            and length + 1e-5 >= 2*diameter, 'STL and job dimensions disagree')
    require(math.isclose(job['area'], math.pi*diameter**2/4, rel_tol=1e-5),
            'Reference area must be pi*diameter^2/4')
    return job, blob, geom


def scalar(x):
    return format(x, '.12g')


def vector(values):
    return '(' + ' '.join(map(scalar, values)) + ')'


def write(path, body, cls='dictionary'):
    path.parent.mkdir(parents=True, exist_ok=True)
    header = ('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class '+cls+
              ';\n    object '+path.name+';\n}\n')
    path.write_bytes((header+body.strip()+'\n').encode('ascii'))


def probes(job, geom):
    # First station is the exported centreline summary. Further stations resolve
    # downstream recovery and two cross-wake profiles through the main station.
    stern = geom['min'][0]
    length, d = job['length'], job['diameter']
    points = [(stern-t*length, 0, 0) for t in (1, .1, .25, .5, .75, 1.5, 2)]
    for t in (-1, -.5, -.25, .25, .5, 1):
        points.extend([(stern-length, t*d, 0), (stern-length, 0, t*d)])
    layout = {**DEFAULT_COUPLING, **job.get('coupling', {})}
    points.extend((x*length, y*d, z*d) for x, y, z in layout.values())
    return points


def controls(case, job, geom, steps, mesh=False):
    body = f"""
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {steps};
deltaT          1;
writeControl    timeStep;
writeInterval   {steps};
writeFormat     ascii;
writePrecision  12;
writeCompression off;
timeFormat      general;
timePrecision   9;
runTimeModifiable false;
"""
    if not mesh:
        locations = '\n        '.join(map(vector, probes(job, geom)))
        body += f"""
functions
{{
    hullForces
    {{
        type forces;
        libs ("libforces.so");
        patches (hull);
        rho rhoInf;
        rhoInf {scalar(job['rho'])};
        CofR (0 0 0);
        log false;
        writeControl timeStep;
        writeInterval 1;
        writePrecision 12;
    }}
    wake
    {{
        type probes;
        libs ("libsampling.so");
        fields (U k omega);
        interpolationScheme cellPoint;
        fixedLocations true;
        includeOutOfBounds true;
        probeLocations
        (
        {locations}
        );
        writeControl timeStep;
        writeInterval 1;
    }}
    wall
    {{
        type yPlus;
        libs ("libfieldFunctionObjects.so");
        log true;
        executeControl timeStep;
        executeInterval {steps};
        writeControl timeStep;
        writeInterval {steps};
    }}
}}
"""
    write(case/'system/controlDict', body)
    write(case/'system/fvSchemes', """
ddtSchemes { default steadyState; }
gradSchemes
{
    default Gauss linear;
    grad(U) cellLimited Gauss linear 1;
}
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }
""")
    write(case/'system/fvSolution', """
solvers
{
    p
    {
        solver GAMG;
        tolerance 1e-8;
        relTol 0.05;
        smoother GaussSeidel;
    }
    "(U|k|omega)"
    {
        solver smoothSolver;
        smoother symGaussSeidel;
        tolerance 1e-9;
        relTol 0.05;
    }
}
SIMPLE
{
    nNonOrthogonalCorrectors 1;
    consistent yes;
}
relaxationFactors
{
    fields { p 0.3; }
    equations { U 0.7; k 0.6; omega 0.6; }
}
""")


def write_mesh(case, job, blob, geom, steps, mode='standard', *, fine=None, assembly=False):
    # Preserve older standalone callers that pass a boolean fine flag.
    if fine is not None or type(mode) is bool:
        mode = 'fine' if (fine if fine is not None else mode) else 'standard'
    controls(case, job, geom, steps, mesh=True)
    stl = case/'constant/triSurface/hull.stl'
    stl.parent.mkdir(parents=True)
    stl.write_bytes(blob)
    length, diameter = job['length'], job['diameter']
    low, high, radius = -6.5*length, 2.5*length, 2*length
    vertices = '\n    '.join(vector((x, y, z)) for z in (-radius, radius)
                             for x, y in ((low,-radius), (high,-radius),
                                          (high,radius), (low,radius)))
    resolution = BASE_CELLS_PER_LENGTH[mode]
    write(case/'system/blockMeshDict', f"""
scale 1;
vertices
(
    {vertices}
);
blocks
(
    hex (0 1 2 3 4 5 6 7) ({9*resolution} {4*resolution} {4*resolution}) simpleGrading (1 1 1)
);
edges ();
boundary
(
    inlet {{ type patch; faces ((1 2 6 5)); }}
    outlet {{ type patch; faces ((0 4 7 3)); }}
    farField
    {{
        type patch;
        faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7));
    }}
);
mergePatchPairs ();
""")
    # Choose local levels from aspect ratio instead of scaling cell count as L^3/D^3.
    level = max(3, min(7, math.ceil(math.log2(10*length/(6*diameter)))))
    if mode == 'pilot' and not assembly:
        level = max(2, level-1)
    wake = max(2, level-1)
    half = 1.15*diameter
    limit = {'pilot': 450000 if assembly else 100000, 'standard': 1500000, 'fine': 3000000, 'finer': 4500000}[mode]
    # Shape-independent first-cell estimate for an SST wall-function mesh.
    # Limit growth across adjacent faces and record the geometry cap separately.
    if assembly:
        design=max(job['speeds'])
        re=design*length/job['nu']
        cf=.075/max(1.,math.log10(re)-2)**2
        ustar=design*math.sqrt(.5*cf)
        fin_spacing=length/(resolution*2**(level+2))
        first=min(.31*fin_spacing,2*36*job['nu']/ustar)
        expansion='1.12'
        layer_def='firstLayerThickness '+scalar(first)+';'
        min_layer=scalar(.35*first)
    else:
        expansion,layer_def,min_layer='1.2','finalLayerThickness 0.35;','0.1'
    write(case/'system/snappyHexMeshDict', f"""
castellatedMesh true;
snap true;
addLayers true;
geometry
{{
    hull.stl
    {{
        type triSurfaceMesh;
        name hull;
    }}
    wakeBox
    {{
        type searchableBox;
        min {vector((-2.65*length,-half,-half))};
        max {vector((.5*length+.15*diameter,half,half))};
    }}
}}
castellatedMeshControls
{{
    maxLocalCells {limit};
    maxGlobalCells {limit};
    minRefinementCells 0;
    nCellsBetweenLevels 3;
    features ();
    refinementSurfaces
    {{
        hull {{ level ({level} {level}); patchInfo {{ type wall; }} }}
    }}
    resolveFeatureAngle 30;
    refinementRegions
    {{
        wakeBox {{ mode inside; levels ((1e15 {wake})); }}
    }}
    locationInMesh {vector((1.843*length,.183*length,.241*length))};
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch 3;
    tolerance 2;
    nSolveIter 40;
    nRelaxIter 6;
    nFeatureSnapIter 10;
    implicitFeatureSnap true;
    explicitFeatureSnap false;
    multiRegionFeatureSnap false;
}}
addLayersControls
{{
    relativeSizes {'false' if assembly else 'true'};
    layers {{ hull {{ nSurfaceLayers 3; }} }}
    expansionRatio {expansion};
    {layer_def}
    minThickness {min_layer};
    nGrow 0;
    featureAngle 60;
    nRelaxIter 5;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedialAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 45;
}}
meshQualityControls
{{
    maxNonOrtho 65;
    maxBoundarySkewness {3.4 if assembly else 20};
    maxInternalSkewness {3.5 if assembly else 4};
    maxConcave 80;
    minVol {scalar(1e-15*length**3)};
    minTetQuality 1e-15;
    minArea -1;
    minTwist 0.02;
    minDeterminant 0.001;
    minFaceWeight 0.05;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
}}
mergeTolerance 1e-6;
""")
    return {'resolution': mode, 'surfaceLevel': level, 'wakeLevel': wake,
            'baseCells': 144*resolution**3, 'cellLimit': limit,
            **({'layerPlan':dict(speed=design,Re=re,frictionVelocity=ustar,targetYPlus=36,
                 thickness=first,estimatedYPlus=first*ustar/(2*job['nu']),geometryLimit=.31*fin_spacing)} if assembly else {}),
            'targetSurfaceCell': length/(resolution*2**level)}


def write_flow(case, job, geom, speed, steps):
    controls(case, job, geom, steps)
    write(case/'constant/transportProperties',
          'transportModel Newtonian;\nnu [0 2 -1 0 0 0 0] '+scalar(job['nu'])+';')
    write(case/'constant/turbulenceProperties', """
simulationType RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
""")
    env=environment(job) or {}
    k=1.5*(env.get('inletIntensity',.01)*speed)**2
    omega=math.sqrt(k)/(.09**.25*env.get('lengthScaleM',.07*job['diameter']))
    for field, dimensions, value, wall in [
        ('U', '0 1 -1', vector((-speed, 0, 0)), 'noSlip'),
        ('p', '0 2 -2', '0', 'zeroGradient'),
        ('k', '0 2 -2', scalar(k), 'kqRWallFunction'),
        ('omega', '0 0 -1', scalar(omega), 'omegaWallFunction'),
        ('nut', '0 2 -1', '0', 'nutkWallFunction')
    ]:
        fixed = 'type fixedValue; value uniform '+value+';'
        gradient = 'type zeroGradient;'
        inlet, outlet, lateral = fixed, gradient, ('type slip;' if field == 'U' else gradient)
        surface = 'type '+wall+';'
        if field == 'p':
            inlet, outlet = gradient, fixed
        if field in ('k', 'omega', 'nut'):
            surface += ' value uniform '+value+';'
        if field == 'nut':
            inlet = outlet = lateral = 'type calculated; value uniform 0;'
        write(case/'0'/field, f"""
dimensions [{dimensions} 0 0 0 0];
internalField uniform {value};
boundaryField
{{
    inlet {{ {inlet} }}
    outlet {{ {outlet} }}
    farField {{ {lateral} }}
    hull {{ {surface} }}
}}
""", 'volVectorField' if field == 'U' else 'volScalarField')
