"""Independent component gates for the current unpowered benchmark."""
import json,sys,re
from pathlib import Path
import numpy as np
def route(case):
    from surface20 import read
    from grid28 import section
    meta=json.loads((case/'condition.json').read_text());out={}
    for name in meta['patches']:
        path=case/'constant/triSurface'/(name+'.stl');p,f,_=read(path);span=np.ptp(np.array(p),axis=0)
        if min(span)<=0:raise ValueError('Flat component')
        axis=None;method='unsupported'
        if name=='hull' and np.argmax(span)==0:method='hull-O'
        elif name in meta.get('hinges',{}):
            axis=int(np.argmax(np.abs(meta['hinges'][name]['axis'])))
            if axis in (1,2):
                section(path,axis);method='section-C'
        out[name]=dict(method=method,spanAxis=axis,extent=span.tolist())
    (case/'routing28.json').write_text(json.dumps(out,indent=2))
    return out
def build(case,kind,n):
    plan=route(case)
    if kind=='junction':
        import junction28
        junction28.generate(case,n)
    elif plan[kind]['method']=='hull-O':
        import structured23
        structured23.generate(case,n,24)
    elif plan[kind]['method']=='section-C':
        from grid28 import section,cgrid
        from external26 import mesh
        a,z=section(case/'constant/triSurface'/(kind+'.stl'),plan[kind]['spanAxis']);c=np.ptp(a[:,0])
        P,w=cgrid(a,n,n//2,.004*c,1.5*c,3*c)
        count=mesh(case,P,w,True)
        if count.get('wall')!=2*n:raise ValueError('Unmatched wake')
        (case/'section28.json').write_text(json.dumps(dict(component=kind,coordinate=z,chord=c,faces=count,panels=n,production=False)))
    else:raise ValueError('Unqualified geometry')
def assess(case,kind,n):
    s=(case/'log.checkMesh').read_text()
    def val(pattern):return float(re.search(pattern,s)[1])
    angle=val(r'non-orthogonality Max:\s*([.eE+\d-]+)');d=val(r'Cell determinant .*?minimum:\s*([.eE+\d-]+)')
    ok='Mesh OK.' in s and 'Failed ' not in s and angle<65 and d>.001 and val(r'Max skewness =\s*([.eE+\d-]+)')<4 and re.search(r'Number of regions:\s+1\b',s) is not None
    (case/'component28.json').write_text(json.dumps(dict(component=kind,n=n,maxNonOrthogonality=angle,minDeterminant=d,passed=ok,production=False)))
    if not ok:raise SystemExit('Component rejected')
if __name__=='__main__':
    action,case,kind,n=sys.argv[1:];case=Path(case)
    if action=='build':build(case,kind,int(n))
    elif action=='patch':
        if kind.startswith('part_'):from external26 import patch
        else:from conforming20 import patch
        patch(case)
    else:assess(case,kind,int(n))
