"""Derive identifiers for each cut from the verified, pre-motion parent assembly."""
from pathlib import Path
import hashlib,json,numpy as np
from grid35 import load,trim,SETS
from gate32 import require,read

def token(ids):
    return hashlib.sha256(np.asarray(ids,dtype='<i4').tobytes()).hexdigest()

def derive(folder):
    q,b=load(folder)
    out={'parent':q['meshSha256'],'hinges':q['condition35']['hinges'],'cuts':{}}
    for kind,parts in SETS.items():
        _,_,bg,_=trim(b['hull'],q,kind)
        ids=np.concatenate([bg]+[np.arange(*q['ranges'][k]) for k in parts])
        require(len(np.unique(ids))==len(ids) and min(ids)>=0 and max(ids)<q['cells'],'Bad parent map')
        out['cuts'][kind]=dict(cells=len(ids),parentIds=token(ids))
    return out

def verify(root,m):
    ref=read(Path('reference35.json'))
    q=ref['cuts'][m['kind']]
    require(m['cells']==q['cells'] and m['parent']==ref['parent'],'Mesh or parent mismatch')
    with np.load(root/'parent35.npz',allow_pickle=False) as z:
        ids=z['ids']
        require(ids.shape==(q['cells'],) and ids.dtype==np.dtype('<i4') and token(ids)==q['parentIds'],'Changed cell ID map')
    require(set(m['markers'])==set(m['poses']) and list(m['ranges'])==['hull',*m['poses']],'Wrong markers or region order')
    for name,h in m['markers'].items():
        require(all(h[k]==ref['hinges'][name][k] for k in ('axis','pivot')),'Changed hinge')
        v=np.asarray(h['neutral'])-np.asarray(h['pivot'])
        require(np.linalg.norm(np.cross(h['axis'],v))>.01,'Ineffective hinge marker')
    return True

if __name__=='__main__':
    require(derive(Path('frozen35'))==read(Path('reference35.json')),'Cut reference has changed')
    print('Seven local control grids match the parent cell IDs and hinge frames')
