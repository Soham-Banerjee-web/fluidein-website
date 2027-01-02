"""Adaptive preprocessing for the public Flusim verification geometry.
No solver result or estimated wall spacing certifies a mesh.
"""
import math,json,re,os,sys,shutil
from pathlib import Path
import flow16,flow15,study13,sweep,wall13,segment13 as seg
import foamcase,run,transient13 as tr
CASE=Path('sweepCase')
CAP=flow16.CAP
ROLES={'hull':(14,1.23,0.45),'part_rudder':(12,1.25,0.45),'part_elevator':(12,1.25,0.45),
       'part_aileron_port':(10,1.28,0.45),'part_aileron_starboard':(10,1.28,0.45)}
MIN_LAYERS=10
FAMILY='adaptive19'
# Recipes retain the same requested wall and wake levels, with different
# transition widths and snap strategies. Never relax quality tolerances.
POLICIES={
    'aligned-double':dict(transition=3,smooth=8,tolerance=1.5,solve=100,relax=12,feature=20,explicit=True,band=1.0,cap=.72,base=2),
    'aligned-buffer':dict(transition=5,smooth=10,tolerance=1.25,solve=120,relax=14,feature=20,explicit=False,band=1.0,cap=.75,base=2),
    'smooth-edge':dict(transition=5,smooth=8,tolerance=1.5,solve=100,relax=12,feature=20,explicit=True,band=1.0,cap=.65),
    'gentle-edge':dict(transition=6,smooth=12,tolerance=1.0,solve=140,relax=16,feature=30,explicit=True,band=1.25,cap=.70),
    'implicit-safe':dict(transition=5,smooth=10,tolerance=1.25,solve=120,relax=14,feature=20,explicit=False,band=1.0,cap=.65),
}
def snap_entry(s,key,value):
    # nRelaxIter also occurs in addLayersControls: edit only snapControls.
    pat=r'(snapControls\s*\{)([^}]+)(\})'
    s,n=re.subn(pat,lambda m:m[1]+set_entry(m[2],key,value)+m[3],s)
    seg.need(n==1,'Missing snapControls');return s
def set_entry(s,key,value):
    s,n=re.subn(r'(?m)^([ \t]*)'+key+r'\s+[^;\n]+;',lambda m:m[1]+key+' '+str(value)+';',s)
    seg.need(n==1,'Missing or ambiguous '+key)
    return s
def save(p,q):
    seg.atomic(p,json.dumps(q,indent=2,allow_nan=False)+'\n')
def prepare(case,flow,grid,policy):
    seg.need(policy in POLICIES,'Unknown core policy')
    cfg=POLICIES[policy]
    # A moderate common surface sequence; concentrate extra levels on sharp
    # fin edges, not every face. Preserve the same geometry and flow.
    flow16.PROFILES['adaptive-seed']=(.45,14,1.23,1,1)
    flow16.prepare(case,flow,grid,'adaptive-seed')
    m=seg.read(case/'condition.json');mesh=m['mesh'];f=case/'system/snappyHexMeshDict'
    s=f.read_text()
    # Restore all four original geometric quality floors; no relaxed fallback.
    for a,b in [('minDeterminant 1e-7;','minDeterminant 0.001;'),('minFaceWeight 0.005;','minFaceWeight 0.05;'),
                ('minTetQuality -1e30;','minTetQuality 1e-15;'),('minVolRatio 0.001;','minVolRatio 0.01;')]:
        s=tr.replace(s,a,b)
    # Limit castellation to a conservative fraction, reserving room for
    # layers. Actual cells and wall faces are measured before extrusion.
    core_cap=int(CAP[grid]*cfg['cap'])
    s=set_entry(s,'maxGlobalCells',core_cap)
    s=set_entry(s,'maxLocalCells',math.ceil(core_cap/3))
    s=set_entry(s,'nCellsBetweenLevels',cfg['transition'])
    # Double uniform background counts, reducing every octree level by one.
    # The physical surface, clearance and wake spacings remain unchanged.
    if cfg.get('base',1)==2:
        block=case/'system/blockMeshDict'
        t,n=re.subn(r'(hex\s*\([^)]*\)\s*\()(\d+)\s+(\d+)\s+(\d+)(\))',
                    lambda v:v[1]+' '.join(str(2*int(v[i])) for i in (2,3,4))+v[5],block.read_text())
        seg.need(n==1,'Expected single uniform background block')
        block.write_text(t)
        # All level declarations are strict known patterns: surface pairs
        # and distance/inside region pairs. Features are generated below.
        s,n=re.subn(r'\blevel \((\d+) (\d+)\)',lambda v:'level ('+str(int(v[1])-1)+' '+str(int(v[2])-1)+')',s)
        seg.need(n==len(mesh['patchTargets']),'Surface level count mismatch')
        def reduce_region(v):
            pairs=re.findall(r'\(([^()]+)\)',v[1])
            seg.need(bool(pairs),'Invalid refinement region')
            return 'levels ('+' '.join('('+p.split()[0]+' '+str(int(p.split()[1])-1)+')' for p in pairs)+');'
        s=re.sub(r'levels \((.*?)\);',reduce_region,s)
        for q in mesh['patchTargets'].values():q['level']-=1
        for gap in mesh.get('gapStudy',{}).get('checks',[]):
            if 'level' in gap:gap['level']-=1
        mesh['surfaceLevel']-=1;mesh['wakeLevel']-=1;mesh['baseCells']*=8
        seg.need(mesh['baseCells']<core_cap,'Background exceeds core budget')
        mesh['backgroundScale']=2
    else:mesh['backgroundScale']=1
    # Widen local transition collars next to the actual surfaces and narrow
    # clearances, not the global domain. Maintain nominal resolution levels.
    for patch in mesh['patchTargets']:
        pat=r'('+patch+r' \{ mode distance; levels \()(.*?)(\); \})'
        def widen(match):
            out=[]
            for pair in re.findall(r'\(([^()]+)\)',match[2]):
                h,level=pair.split()
                out.append('('+foamcase.scalar(float(h)*cfg['band'])+' '+level+')')
            seg.need(bool(out),'Missing surface band '+patch)
            return match[1]+' '.join(out)+match[3]
        s,n=re.subn(pat,widen,s);seg.need(n==1,'Missing band '+patch)
    for gap in mesh.get('gapStudy',{}).get('checks',[]):
        if not gap.get('region') or cfg['band']<=1:continue
        lo,hi=gap['lower'],gap['upper']
        pad=.25*gap['clearanceM']
        lower=foamcase.vector(tuple(x-pad for x in lo));upper=foamcase.vector(tuple(x+pad for x in hi))
        pat=r'('+gap['region']+r' \{ type searchableBox; min )\([^)]*\)(; max )\([^)]*\)(; \})'
        s,n=re.subn(pat,lambda m:m[1]+lower+m[2]+upper+m[3],s)
        seg.need(n==1,'Missing local gap region '+gap['region'])
    fins=[p for p in mesh['patchTargets'] if p!='hull']
    features=[];data=[]
    # Avoid the prior isolated one-level edge spike. Use the same nominal
    # surface level for explicit sharp edges; implicit mode is a separate retry.
    for p in fins:
        level=mesh['patchTargets'][p]['level']
        features.append(f'        {{ file "{p}.eMesh"; level {level}; }}')
        data.append(f'{p}.stl\n{{\n    extractionMethod extractFromSurface;\n    extractFromSurfaceCoeffs {{ includedAngle 150; }}\n    writeObj no;\n}}')
    foamcase.write(case/'system/surfaceFeatureExtractDict','\n'.join(data)+'\n')
    if cfg['explicit']:
        s=tr.replace(s,'features ();','features\n    (\n'+'\n'.join(features)+'\n    );')
    for key,val in [('nSmoothPatch',cfg['smooth']),('tolerance',cfg['tolerance']),
                    ('nSolveIter',cfg['solve']),('nRelaxIter',cfg['relax']),
                    ('nFeatureSnapIter',cfg['feature']),
                    ('explicitFeatureSnap',str(cfg['explicit']).lower()),
                    ('implicitFeatureSnap',str(not cfg['explicit']).lower())]:
        s=snap_entry(s,key,val)
    s=tr.replace(s,'addLayers true;','addLayers false;')
    f.write_text(s)
    mesh.update(cellLimit=CAP[grid],coreBudget=core_cap,meshFamily=FAMILY,corePolicy=policy,
                featureRefinement={p:mesh['patchTargets'][p]['level'] for p in fins} if cfg['explicit'] else {},
                snapPolicy=cfg)
    m.update(meshFamily=FAMILY,retryProfile=policy,numerics='adaptive19: projected initial velocity; steady SST; bounded upwind; unscaled GAMG')
    save(case/'condition.json',m)
    print('ADAPT17 PLAN',flow,grid,policy,'core cap',core_cap,'final cap',CAP[grid])
def diagnostic(case):
    """Record stage-local defect counts; never substitute a diagnostic for a gate."""
    rows={}
    for stage in ('cast','core','checkMesh'):
        path=case/('log.'+stage+'Check' if stage!='checkMesh' else 'log.checkMesh')
        if not path.exists():continue
        text=path.read_text(errors='replace')
        row={'passed':'Mesh OK.' in text and not re.search(r'Failed [1-9]\d* mesh checks?',text)}
        for key,pattern in [('cells',r'^\s*cells:\s*(\d+)'),
                            ('concaveCells',r'Concave cells .*?number of cells:\s*(\d+)'),
                            ('concaveFaces',r'There are (\d+) faces with concave angles'),
                            ('warpedFaces',r'Writing (\d+) warped faces'),
                            ('failedChecks',r'Failed (\d+) mesh checks?')]:
            v=re.search(pattern,text,re.M)
            if v:row[key]=int(v[1])
        if row['passed']:row.setdefault('concaveCells',0)
        if row.get('cells') and 'concaveCells' in row:
            row['concaveFraction']=row['concaveCells']/row['cells']
        row['errors']=[l.strip() for l in text.splitlines() if l.lstrip().startswith('***')]
        rows[stage]=row
    save(case/'concavityDiagnostics.json',rows)
    print('ADAPT18 DIAGNOSTICS',rows)
    return rows
def patch_faces(boundary,patches):
    counts={}
    for p in patches:
        match=re.search(r'\b'+re.escape(p)+r'\s*\{([^}]+)\}',boundary)
        seg.need(match and re.search(r'\btype\s+wall\s*;',match[1]),'Missing wall '+p)
        counts[p]=int(run.read_number(match[1],r'\bnFaces\s+(\d+)',p+' faces'))
        seg.need(counts[p]>=20,'Underresolved wall '+p)
    return counts
def layer_plan(meta,core,faces,variant,feedback=None):
    seg.need(variant in ('balanced','edge-safe','rudder-safe'),'Unknown layer variant')
    mesh=meta['mesh'];base=mesh['wallPlan13'];cap=mesh['cellLimit']
    seg.need(set(faces)==set(base['patches'])==set(ROLES),'Unsupported/missing patches')
    seg.need(core>0 and core<cap and all(type(x) is int and x>0 for x in faces.values()),'Invalid core measurements')
    # upper estimate: one additional cell per wall face per requested layer,
    # plus 15% margin for mapping/transition uncertainty. Final cap is strict.
    mincost=math.ceil(1.15*MIN_LAYERS*sum(faces.values()))
    seg.need(core+mincost<=cap,'Core leaves insufficient budget for ten prisms per wall')
    remaining=cap-core;plans={}
    if feedback is not None:
        seg.need(all(feedback.get(k)==meta.get(m) for k,m in [('flow','pose'),('condition','condition'),('archiveSha256','archiveSha256')]),
                 'Feedback geometry or flow differs')
        seg.need(set(feedback.get('patches',{}))==set(faces),'Incomplete feedback patches')
    for p,q in base['patches'].items():
        wanted,growth,target=ROLES[p]
        if variant=='edge-safe' and p!='hull':
            wanted=10;growth=1.28;target=.60
        if variant=='rudder-safe' and p!='hull':
            wanted=10;growth=1.15 if p=='part_rudder' else 1.22;target=.45
        if feedback is not None:
            row=feedback['patches'][p];h=row['suggestedFirstLayerM']
            seg.need(math.isfinite(h) and h>0,'Invalid measured feedback')
            target=min(target,max(.2,h*base['frictionVelocity']/(2*base['nu'])))
        first=2*base['nu']*target/base['frictionVelocity']
        gap=q['minimumGapM'] or math.inf
        for n in range(wanted,MIN_LAYERS-1,-1):
            stack=first*sum(growth**i for i in range(n));last=first*growth**(n-1)
            if stack<=.25*gap and last<=.85*q['localCellM']:break
        else:raise ValueError(p+' cannot fit required prism stack')
        plans[p]=dict(q,layers=n,firstLayerM=first,lastLayerM=last,stackM=stack,growth=growth,estimatedYPlus=target)
    def cost():return math.ceil(1.15*sum(faces[p]*q['layers'] for p,q in plans.items()))
    while cost()>remaining:
        # Remove only surplus layers, never the minimum 10. Keep lower
        # count where prism growth is already difficult.
        eligible=[p for p,q in plans.items() if q['layers']>MIN_LAYERS]
        seg.need(bool(eligible),'Layer cell budget exhausted')
        p=max(eligible,key=lambda p:faces[p]*(plans[p]['layers']-MIN_LAYERS))
        q=plans[p];q['layers']-=1;g=q['growth'];h=q['firstLayerM']
        q['lastLayerM']=h*g**(q['layers']-1);q['stackM']=h*sum(g**i for i in range(q['layers']))
    return dict(coreCells=core,wallFaces=faces,estimatedLayerCells=cost(),estimatedFinalCells=core+cost(),
                cellLimit=cap,layerVariant=variant,patches=plans)
def configure_layers(case,variant):
    m=seg.read(case/'condition.json')
    log=(case/'log.coreCheck').read_text()
    b=(case/'coreBoundary').read_text()
    core=run.check_mesh(log,b)['cells'];faces=patch_faces(b,m['patches'])
    feedback=seg.read(Path(os.environ['WALL_FEEDBACK'])) if os.environ.get('WALL_FEEDBACK') else None
    p=layer_plan(m,core,faces,variant,feedback)
    base=m['mesh']['wallPlan13'];base['patches']=p['patches'];base['requestedLayers']=max(q['layers'] for q in p['patches'].values())
    # Retain the existing measured-layer gate, with per-wall plan parameters.
    m['mesh']['adaptiveBudget']=p
    m['mesh']['layerVariant']=variant
    m['retryProfile']=m['mesh']['corePolicy']+'/'+variant
    if feedback is not None:
        m['retryProfile']+='/measured-'+seg.digest([Path(os.environ['WALL_FEEDBACK'])],Path(os.environ['WALL_FEEDBACK']).parent)[:12]
    f=case/'system/snappyHexMeshDict'
    s=(case/'system/snappyCoreDict').read_text()
    for key,val in [('castellatedMesh','false'),('snap','false'),('addLayers','true')]:s=set_entry(s,key,val)
    for name,q in p['patches'].items():
        row=f"{name} {{ nSurfaceLayers {q['layers']}; firstLayerThickness {foamcase.scalar(q['firstLayerM'])}; expansionRatio {foamcase.scalar(q['growth'])}; minThickness {foamcase.scalar(.1*q['stackM'])}; }}"
        pattern=r'(?m)^([ \t]*)'+re.escape(name)+r' \{ nSurfaceLayers [^\n]+\}'
        s,n=re.subn(pattern,lambda v:v[1]+row,s);seg.need(n==1,'Missing layer row '+name)
    # Improve layer quality through more normal smoothing, not quality floor
    # relaxation. A separate attempt retains the exact same snapped core.
    if variant=='edge-safe':
        s=set_entry(s,'nSmoothThickness',8)
        s=set_entry(s,'nSmoothNormals',12)
        s=set_entry(s,'featureAngle',100)
    if variant=='rudder-safe':
        for key,val in [('nSmoothSurfaceNormals',8),('nSmoothNormals',15),
                        ('nSmoothThickness',12),('featureAngle',105),
                        ('maxFaceThicknessRatio',.5),('maxThicknessToMedialRatio',.3),
                        ('nLayerIter',160)]:
            s=set_entry(s,key,val)
    f.write_text(s)
    save(case/'condition.json',m);save(case/'adaptiveBudget.json',p)
    print('ADAPT17 BUDGET',p)
def quality(case):
    m=seg.read(case/'condition.json')
    q={'flow':m['pose'],'grid':m['grid'],'policy':m['retryProfile'],'passed':False}
    try:
        mesh=study13.mesh_read(case,m)
        q.update(cells=mesh['cells'],wallRows=mesh['lastLayerRows'],layerPassed=mesh['layerPassed'])
        seg.need(mesh['layerPassed'],mesh.get('layerFailure','Layer gate failed'))
        # Additional independent observed mesh evidence from strict checkMesh.
        q['passed']=True
    except Exception as e:q['error']=str(e)
    save(case/'adaptiveQuality.json',q)
    print('ADAPT17 QUALITY',q)
    if not q['passed']:raise SystemExit(2)
def classify(stage,case,code):
    logs={'core':['log.compatibility','log.surfaceCheck','log.blockMesh','log.featureExtract','log.coreDecompose','log.cast','log.castCheck','log.castBasic','log.castReconstruct','log.core','log.coreCheck','log.coreReconstruct'],'layers':['log.snappyHexMesh','log.checkMesh','log.layerReconstruct']}
    s='\n'.join((case/n).read_text(errors='replace')[-24000:] for n in logs.get(stage,[]) if (case/n).is_file())
    if 'Invalid option:' in s or 'unsupported option:' in s:reason='command-compatibility'
    elif code in (137,9) or 'Killed' in s:reason='resource-termination' 
    elif 'FOAM FATAL' in s:reason='openfoam-fatal'
    elif 'Failed ' in s:reason='mesh-quality'
    else:reason='command-or-quality-gate'
    q=dict(stage=stage,exitCode=code,category=reason,confirmedOOM=False,
           diagnosticLines=[l.strip()[:240] for l in s.splitlines() if 'Invalid option:' in l or 'unsupported option:' in l or 'FOAM FATAL' in l or 'Killed' in l][-8:])
    q['meshDiagnostics']=diagnostic(case)
    save(case/'failure17.json',q);print('ADAPT17 FAILURE',q)
def feedback(case):
    """Propose per-wall height correction from a completed, individually solved
    wall sample. No changes to an already accepted mesh or solver result."""
    q=flow15.report(case);out=dict(eligibleForLoads=q['passed'],patches={},scope='next refinement proposal only', flow=q['flow'],grid=q['grid'],condition=q['condition'],archiveSha256=q['archiveSha256'])
    point=q.get('point',{});walls=point.get('quality',{}).get('yPlus',{})
    m=seg.read(case/'condition.json')
    for p,stats in walls.items():
        old=m['mesh']['wallPlan13']['patches'][p]['firstLayerM']
        factor=max(.25,min(1.0,1.5/max(stats['mean'],1e-9),4.0/max(stats['max'],1e-9)))
        out['patches'][p]=dict(previousFirstLayerM=old,suggestedFirstLayerM=old*factor,measured=stats,
                               factor=factor,requiresNewMesh=True)
    save(case/'adaptiveFeedback.json',out)
    if not q['passed']:raise SystemExit(2)
if __name__=='__main__':
    a=sys.argv[1]
    if a=='make':prepare(CASE,os.environ['FLOW'],os.environ['GRID'],sys.argv[2])
    elif a=='layers':configure_layers(CASE,sys.argv[2])
    elif a=='gate':quality(CASE)
    elif a=='diagnose':diagnostic(CASE)
    elif a=='classify':classify(sys.argv[2],CASE,int(sys.argv[3]))
    elif a=='report':feedback(CASE)
    else:raise ValueError(a)
