#!/usr/bin/env python3
"""SVA 3754 Table 2. Isolated prescribed rotor wake screen, independent of AUV loads.

OpenCFD OpenFOAM v2606. Run with Flusim's case generator on PYTHONPATH.
Generate using 'make', then run blockMesh, checkMesh, topoSet, decomposePar
and mpirun -np 4 pimpleFoam -parallel in sweepCase. Finish with 'report'.
"""
import argparse
import base64
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import foamcase
from foamcase import vector, scalar, write, require
import rotor13
import sweep_geometry as sg
import transient13
import time_history13 as history
from run import monitor

DIAM, VA, N, KT, KQ = .250, 7.204, 23., .250, .0725
RHO, NU = 997.1, .903e-6  # SVA workshop Case 2.2, slide 5
XC = -.5
RADII = [.40, .45, .50, .55, .60, .65, .70, .75, .80, .85, .90, .95, .97, 1., 1.05, 1.10]
PLANES = [.1, .2]
COMPONENTS = ('axial', 'tangential', 'radial')
CASE = Path('sweepCase')
REPORT = 'https://www.sva-potsdam.de/wp-content/uploads/2016/03/SVA-report-3754.pdf'


def mesh(case, n):
    # 2.6 m long K15A small section with square slip walls and sharp corners.
    # Core cells are cubic. Outer grading preserves the same domain on all grids.
    nx, ny = n//2, 5*n//4
    ax, ay = round(.8*n), round(.30*n)
    vertices = '\n'.join(vector((XC+x,y,z)) for z in (-.3,.3)
                         for x,y in ((-1.3,-.3),(1.3,-.3),(1.3,.3),(-1.3,.3)))
    xgrade = f'((1.2375 {ax} 0.05) (0.125 {nx} 1) (1.2375 {ax} 20))'
    ygrade = f'((0.14375 {ay} 0.333333333333) (0.3125 {ny} 1) (0.14375 {ay} 3))'
    shape = (2*ax+nx,2*ay+ny,2*ay+ny)
    write(case/'system/blockMeshDict',f"""
scale 1;
vertices (
{vertices}
);
blocks
(
    hex (0 1 2 3 4 5 6 7) {vector(shape)} simpleGrading ({xgrade} {ygrade} {ygrade})
);
edges ();
boundary
(
    inlet {{ type patch; faces ((1 2 6 5)); }}
    outlet {{ type patch; faces ((0 4 7 3)); }}
    farField {{ type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }}
);
mergePatchPairs ();
""")
    return shape


def prepare(args,case=CASE):
    # The support centre leaves the full quarter-diameter disk thickness.
    case.mkdir(parents=True,exist_ok=False)
    row = dict(speed=VA,rpm=N*60,alphaDeg=0,betaDeg=0)
    job = dict(length=DIAM,diameter=DIAM,nu=NU,rho=RHO)
    prop = dict(center=[XC,0,0],diameter=DIAM,kt=KT)
    shape=mesh(case,args.grid)
    foamcase.write_flow(case,job,{'min':[XC,0,0]},VA,1000)
    for path in (case/'0').iterdir():
        path.write_text(re.sub(r'(?m)^    hull .*\n','',path.read_text()))
    meta = dict(bodyToWind=sg.wind_matrix(row),surfaceLevel=1,targetSurfaceCell=DIAM/args.grid)
    meta['disk'],_,_=sg.disk_source(case,prop,row,meta['bodyToWind'],job,meta,{})
    if args.model=='rotor':
        spec=rotor13.apply(case,job,dict(propeller=prop),row,meta,kq=KQ,blades=5,
                           direction=1,hub_ratio=.3,ramp_turns=1)
    else:
        spec=None  # Leave the v1.2 steady no-swirl source on the same transient grid.
    dt=1/(N*200*args.dt)
    warm,turns=5,4
    clock=dict(start=warm/N,end=(warm+turns)/N,bladePassHz=N*5,maxDeltaT=dt,maxCo=.55)
    transient13.pimple(case,clock)
    # Orthogonal mesh. PISO pressure correction on every step, two correctors.
    sol=case/'system/fvSolution'
    sol.write_text(sol.read_text().replace('nOuterCorrectors 2;','nOuterCorrectors 1;')
                   .replace('nNonOrthogonalCorrectors 1;','nNonOrthogonalCorrectors 0;'))
    write(case/'system/decomposeParDict','numberOfSubdomains 4; method scotch;')
    probes=[]
    for x in PLANES:
        for rr in RADII:
            # Diagonal transect. Positive along-flow = -x, swirl = ex cross radial.
            rp=-rr*DIAM/(2*math.sqrt(2))
            probes.append(vector((XC-x*DIAM,rp,rp)))
    locs='\n'.join(probes)
    write(case/'system/controlDict',f"""
application pimpleFoam;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {scalar(clock['end'])};
deltaT {scalar(dt)};
adjustTimeStep no;
writeControl timeStep;
writeInterval {(warm+turns)*200*args.dt};
purgeWrite 1;
writeFormat ascii;
writePrecision 13;
timeFormat general;
timePrecision 13;
runTimeModifiable false;
functions
{{
    wake
    {{
        type probes;
        libs ("libsampling.so");
        fields (U);
        interpolationScheme cellPoint;
        fixedLocations true;
        includeOutOfBounds true;
        probeLocations (
            {locs}
        );
        writeControl timeStep;
        writeInterval 1;
        writePrecision 13;
    }}
}}
""")
    config=dict(model=args.model,grid=args.grid,shape=shape,dtDivisor=args.dt,
                cells=math.prod(shape),steps=(warm+turns)*200*args.dt,
                clock=clock,source=spec,reference=REPORT,diameterM=DIAM,
                Kt=KT,Kq=KQ,VA=VA,rps=N,nu=NU,rho=RHO,thrustN=meta['disk']['thrustN'],
                xOverD=PLANES,rOverR=RADII,wall="Square slip, no hub or strut solid",
                warmupTurns=warm,averageTurns=turns)
    (case/'input.json').write_text(json.dumps(config,indent=2))
    print(json.dumps(config))
    return config


def reduce(case=CASE):
    cfg=json.loads((case/'input.json').read_text())
    log=(case/'log.pimpleFoam').read_text(errors='replace')
    check=(case/'log.checkMesh').read_text()
    require('Mesh OK' in check and int(re.search(r'cells:\s+(\d+)',check)[1])==cfg['cells'],
            'Unexpected mesh size or quality')
    clock=cfg['clock']
    times=[float(v) for v in re.findall(r'(?m)^Time\s*=\s*([0-9.e+\-]+)\s*$',log)]
    require(len(times)==cfg['steps'] and re.search(r'(?m)^\s*End\s*$',log) and
            all(math.isclose(i*clock['maxDeltaT'],t,abs_tol=1.e-11)
                for i,t in enumerate(times,1)), 'Incomplete time interval')
    issues=[]
    audit=None
    if cfg['source']:
        audit=rotor13.audit(log,cfg['source'])
        require(audit['steps']==len(times),'Rotor steps incomplete')
    quality={}
    try:
        _,quality=history.solver_clock(log,clock)
    except ValueError as err:
        issues.append(str(err))
    co=[float(x) for x in re.findall(r'Courant Number mean:.*?max:\s*([0-9.e+\-]+)',log)]
    require(len(co)>=len(times),'Incomplete Courant diagnostics')
    quality['maxCo']=max(co)
    if max(co)>clock['maxCo']:issues.append('Courant number above design limit')
    win=history.Window(times,clock)
    raw=history.records(monitor(case/'postProcessing/wake','U'),3*len(PLANES)*len(RADII),
                        times,win.first)
    profile=[]
    for x in PLANES:
        for rr in RADII:
            off=3*len(profile)
            xyz=[(r[off],r[off+1],r[off+2]) for r in raw]
            comp=[(-u/VA,(v-w)/(math.sqrt(2)*VA),-(v+w)/(math.sqrt(2)*VA)) for u,v,w in xyz]
            stats=[win.stats(v) for v in zip(*comp)]
            profile.append(dict(xOverD=x,rOverR=rr,mean=[s['mean'] for s in stats],
                                halfChange=[s['halfChange'] for s in stats],
                                bpf=[s['bpfAmplitude'] for s in stats]))
    drift=max(math.hypot(*r['halfChange']) for r in profile)
    if drift>.02:issues.append('Wake mean changed by more than 0.02 VA between halves')
    fingerprint=hashlib.sha256()
    for name in ('points','faces','owner','neighbour','boundary'):
        with (case/'constant/polyMesh'/name).open('rb') as f:
            for block in iter(lambda:f.read(1048576),b''):fingerprint.update(block)
    summary=dict(input=cfg,quality=quality,sourceAudit=audit,maxHalfChange=drift,
                 meshSha256=fingerprint.hexdigest(),
                 passed=not issues,issues=issues,profile=profile,componentOrder=COMPONENTS,
                 units='velocity divided by VA',
                 sha256=hashlib.sha256(monitor(case/'postProcessing/wake','U').read_bytes()).hexdigest())
    out=json.dumps(summary,allow_nan=False,separators=(',',':'))
    (case/'vp1304.json').write_text(out+'\n')
    print('VP1304',cfg['model'],cfg['grid'],cfg['dtDivisor'],quality,issues,drift)
    packed=base64.b64encode(gzip.compress(out.encode(),mtime=0)).decode()
    for off in range(0,len(packed),1200):print('VP_RESULT:'+packed[off:off+1200])
    print('VP_SHA256:'+hashlib.sha256(out.encode()).hexdigest())
    return summary


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['make','report'])
    p.add_argument('--grid',type=int,choices=[16,24,32,40,48,56,64],default=16)
    p.add_argument('--dt',type=int,choices=[1,2,4,8],default=1)
    p.add_argument('--model',choices=['rotor','disk'],default='rotor')
    a=p.parse_args()
    prepare(a) if a.action=='make' else reduce()
