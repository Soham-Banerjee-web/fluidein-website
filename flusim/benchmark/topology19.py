"""Native OpenFOAM label-list topology audit; no quality-gate override."""
import array, sys, re, json
from pathlib import Path

def labels(path):
    data=path.read_bytes()
    header=re.search(rb'FoamFile\s*\{(.*?)\}',data,re.S)
    if not header:raise ValueError('No FoamFile header: '+str(path))
    h=header[1]; tail=data[header.end():]
    m=re.search(rb'(?m)^\s*(\d+)\s*\(',tail)
    if not m:raise ValueError('No label list: '+str(path))
    n=int(m[1]); body=tail[m.end():]
    if re.search(rb'format\s+ascii\s*;',h) or re.search(rb'class\s+cellSet\s*;',h):
        payload=body.split(b')',1)[0]
        if not re.fullmatch(rb'\s*(?:-?\d+\s*)*',payload):raise ValueError('Invalid textual labels')
        out=array.array('q',map(int,payload.split()))
    elif re.search(rb'format\s+binary\s*;',h):
        arch=re.search(rb'label=(32|64)',h)
        if not arch:raise ValueError('Unknown binary label width')
        width=int(arch[1])//8
        # OpenFOAM binary blocks may start immediately after '(' or after a newline.
        starts=[i for i in range(min(3,len(body))) if not body[:i].strip() and body[i+n*width:].lstrip().startswith(b')')]
        if len(starts)!=1:raise ValueError('Ambiguous binary label payload: '+str(path))
        i=starts[0];out=array.array('i' if width==4 else 'q')
        out.frombytes(body[i:i+n*width])
        if (b'MSB' in h)!=(sys.byteorder=='big'):out.byteswap()
    else:raise ValueError('Unsupported format')
    if len(out)!=n:raise ValueError('Label count mismatch')
    return out

def audit(case, stage):
    poly=case/'constant/polyMesh'; owner=labels(poly/'owner');nei=labels(poly/'neighbour')
    n=max(max(owner),max(nei,default=-1))+1
    level=array.array('i',[-1])*n
    ranks=sorted(case.glob('processor[0-9]*'))
    if not ranks:raise ValueError('No decomposed refinement levels')
    for rank in ranks:
        p=rank/'constant/polyMesh'
        local=labels(p/'cellLevel'); addressing=labels(p/'cellProcAddressing')
        if len(local)!=len(addressing):raise ValueError('Rank addressing mismatch')
        for cell,l in zip(addressing,local):
            if not 0<=cell<n or level[cell]!=-1 or l<0:raise ValueError('Bad cell map')
            level[cell]=l
    if min(level)<0:raise ValueError('Incomplete reconstructed cell-level map')
    defect_path=poly/'sets/concaveCells'
    defects=set(labels(defect_path)) if defect_path.exists() else set()
    if any(not 0<=x<n for x in defects):raise ValueError('Defective cell index outside mesh')
    transition=set(); faces=0; maxjump=0
    for a,b in zip(owner,nei):
        delta=abs(level[a]-level[b])
        if delta:
            transition.update((a,b));faces+=1;maxjump=max(maxjump,delta)
    overlap=len(defects&transition)
    return dict(stage=stage,available=True,cells=n,concaveCells=len(defects),
                transitionFaces=faces,transitionCells=len(transition),maxLevelJump=maxjump,
                defectCellsAtTransition=overlap,
                fractionDefectiveAtTransition=overlap/len(defects) if defects else None,
                fractionAllAtTransition=len(transition)/n,
                note='Transition adjacency uses reconstructed owner/neighbour plus rank cellLevel and cellProcAddressing.')
if __name__=='__main__':
    case=Path(sys.argv[1]);stage=sys.argv[2]
    try:q=audit(case,stage)
    except Exception as e:q=dict(stage=stage,available=False,error=str(e))
    p=case/'meshDiagnostics'/stage/'topology.json';p.parent.mkdir(parents=True,exist_ok=True)
    p.write_text(json.dumps(q,indent=2)+'\n')
    print('ADAPT19 TOPOLOGY',q)
