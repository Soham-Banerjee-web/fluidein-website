"""Local geometric checks before snappy meshing, no changes to force acceptance."""
from math import ceil,log2
from foamcase import require, vector, BASE_CELLS_PER_LENGTH
import clearance

def apply(case,meta,count):
    require(type(count)==int and 3<=count<=8, 'Choose 3 to 8 cells across a narrow control clearance')
    tri=case/'constant/triSurface'
    patches=meta['mesh']['patchTargets']
    fins=[name for name in patches if name in meta['hinges']]
    require(fins,'Automatic gap refinement needs at least one moving control surface')
    ref=BASE_CELLS_PER_LENGTH[meta['mesh']['resolution']]/BASE_CELLS_PER_LENGTH['pilot']
    try:
        solids={name:clearance.Solid.stl((tri/(name+'.stl')).read_bytes()) for name in patches}
        pairs=clearance.distances(solids,fins,clearance.Budget(500000))
    except clearance.Unresolved as exc:
        raise ValueError('Control gap unresolved. '+str(exc)) from exc
    regions=[];definitions=[];checks=[];seen=set()
    for (fin,peer),(state,_,gap,a,b) in pairs.items():
        if fin not in fins or (peer,fin) in seen:continue
        seen.add((fin,peer))
        require(state=='clear' and gap>0,fin+' / '+peer+' '+state+'. Recheck all control angles and part positions.')
        # Preserve the same integer level offset throughout a grid sequence. Sizing
        # from each current grid separately can coarsen the gap on a finer grid.
        base=patches[fin]
        extra=max(0,ceil(log2(base['cell']*ref*count/gap)))
        level=base['level']+extra
        require(extra<=3 and level<=9,'Narrow gap between '+fin+' and '+peer+' needs more than the supported local levels')
        item=dict(parts=[fin,peer],clearanceM=gap,witness=[a,b],extraLevels=extra)
        checks.append(item)
        if not extra:continue
        cell=base['cell']/2**extra
        pad=1.25*gap
        lo=[min(x,y)-pad for x,y in zip(a,b)]
        hi=[max(x,y)+pad for x,y in zip(a,b)]
        name='controlGap'+str(len(regions))
        item.update(region=name,cell=cell,level=level,nominalCells=gap/cell,lower=lo,upper=hi)
        definitions.append(f'    {name} {{ type searchableBox; min {vector(lo)}; max {vector(hi)}; }}\n')
        regions.append(f'        {name} {{ mode inside; levels ((1e15 {level})); }}\n')
    path=case/'system/snappyHexMeshDict'
    text=path.read_text()
    first='    wakeBox\n';second='        wakeBox { mode'
    require(text.count(first)==1 and text.count(second)==1,'Unexpected or repeated refinement dictionary')
    require('controlGap' not in text,'Gap refinement already configured')
    text=text.replace(first,''.join(definitions)+first).replace(second,''.join(regions)+second)
    path.write_bytes(text.encode('ascii'))
    meta['mesh']['gapStudy']={'pilotTarget':count,'checks':checks,'boxes':len(regions),'scope':'Local nominal spacing near the closest surface pair. Check final mesh slices.'}
    return meta['mesh']['gapStudy']
