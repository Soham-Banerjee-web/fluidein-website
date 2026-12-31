"""Reproduce published v1.3 geometry with a thinner elevator. No user uploads."""
import json,hashlib,sys,os,math,re,zipfile,shutil
from pathlib import Path
import fixture13 as fixture
import study13

case=Path('sweepCase')
def make(name):
    ratio,grid,pose=name.split('-')
    if ratio!='100':
        fixture.change(Path('multipart.zip'),Path('variant.zip'),int(ratio)/100)
        Path('multipart.zip').rename('parent.zip')
        Path('variant.zip').rename('multipart.zip')
    study13.ARCHIVE=fixture.sha(Path('multipart.zip').read_bytes())
    os.environ.update(FIN_LEVEL='1',LAYER='edge')
    study13.prepare(case,grid,pose,1,'full')
    spec=json.loads(Path('recheck13.json').read_text())[name]
    surface=case/'constant/triSurface/assembly.stl'
    if fixture.sha(surface.read_bytes())!=spec['surfaceSha256']:raise ValueError('Wrong assembly')
    target=case/'system/snappyHexMeshDict'
    target.write_text(spec['snappy'])
    control=case/'system/controlDict'
    text=control.read_text().replace('timePrecision 12;', 'timePrecision 15;').replace('        writeFields false;\n','')
    # Short integration checks startup only. No force averages from this test.
    text=text.replace('endTime 6.825;', 'endTime 0.00010;')
    if 'endTime 0.00010;' not in text:raise ValueError('Expected short run')
    control.write_text(text)
    print('Surface SHA256',spec['surfaceSha256'],'snappy SHA256',fixture.sha(target.read_bytes()))
    m=json.loads((case/'condition.json').read_text())
    m['mesh']['cellLimit']=spec['cap']
    m['mesh']['patchTargets']=spec['patchTargets']
    (case/'condition.json').write_text(json.dumps(m))

def first(f):
    for raw in f:
        if raw.strip().isdigit():
            n=int(raw)
            if next(x for x in f if x.strip()).strip()!=b'(': raise ValueError('Bad list')
            return n
    raise ValueError('Expected ASCII polyMesh')

def walls():
    """Extract a lossless, compact boundary subset for local geometry checks."""
    mesh=case/'constant/polyMesh'
    dest=Path('wetted')
    dest.mkdir()
    patches=[]
    for k,b in re.findall(r'(?m)^\s*(hull|part_\w+)\s*\{([^}]+)\}',(mesh/'boundary').read_text()):
        a,c=[int(re.search(key+r'\s+(\d+);',b)[1]) for key in ('startFace','nFaces')]
        patches.append((a,a+c,k))
    patches.sort()
    assert len(patches)==5
    ids={}
    idx=0
    faces=0
    preamble='FoamFile\n{\nformat ascii;\n}\n'
    with (mesh/'faces').open('rb') as stream,(dest/'faces').open('w') as out,(dest/'boundary').open('w') as wall:
        n=first(stream)
        out.write(preamble+str(sum(b-a for a,b,k in patches))+'\n(\n')
        for a,b,k in patches:
            assert idx<=a<b<=n
            wall.write(k+'\n{\n type wall;\n nFaces '+str(b-a)+';\n startFace '+str(faces)+';\n}\n')
            while idx<b:
                raw=next(stream).strip()
                if not raw:continue
                while b')' not in raw:raw+=b' '+next(stream).strip()
                if idx>=a:
                    count,data=raw.split(b'(')
                    row=[ids.setdefault(int(m),len(ids)) for m in data.split(b')')[0].split()]
                    assert len(row)==int(count)>=3
                    out.write(str(len(row))+'('+' '.join(map(str,row))+')\n')
                    faces+=1
                idx+=1
        out.write(')\n')
    pts=[None]*len(ids)
    with (mesh/'points').open('rb') as f:
        count=first(f)
        for i,l in enumerate(x.strip() for x in f if x.strip()):
            if i>=count:break
            if i in ids:pts[ids[i]]=l.decode()
    (dest/'points').write_text(preamble+str(len(ids))+'\n(\n'+'\n'.join(pts)+'\n)\n')
    print('Retained all',faces,'wall faces and',len(ids),'points')

def report():
    mesh=study13.mesh_read(case,json.loads((case/'condition.json').read_text()))
    q=dict(cells=mesh['cells'],layers=mesh['lastLayerRows'],passedLayers=mesh['layerPassed'],
           maxNonOrtho=mesh['maxNonOrtho'],maxSkew=mesh['maxSkew'],patchFaces=mesh['patchFaces'])
    if (case/'log.pimpleFoam').exists():
        s=(case/'log.pimpleFoam').read_text()
        times=re.findall(r'(?m)^Time = ([0-9eE+.-]+)',s)
        co=re.findall('Courant Number mean: .*?max: ([0-9eE+.-]+)',s)
        q.update(steps=len(times),end=float(times[-1]) if times else 0,peakCo=max(map(float,co),default=None),
                 finished=bool(re.search(r'(?m)^End\s*$',s)))
    print('CASE13CHECK '+json.dumps(q))
    walls()
if __name__=='__main__':
    if sys.argv[1]=='make':make(sys.argv[2])
    else:report()
