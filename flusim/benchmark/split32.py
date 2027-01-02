"""Summarise native quality on an identical tetra core with and without prisms."""
import json,re
from pathlib import Path
def stats(text):
    def get(pattern,default=0):
        match=re.search(pattern,text,re.M)
        return int(match[1]) if match else default
    if not re.search(r'^End\s*$',text,re.M):raise ValueError('Incomplete native mesh report')
    return dict(cells=get(r'^\s*cells:\s*(\d+)',-1),tetrahedra=get(r'^\s*tet(?:rahedra|s):\s*(\d+)',-1),
                prisms=get(r'^\s*prisms:\s*(\d+)',-1),
                openCells=get(r'number of open cells\s+(\d+)'),
                negative=get(r'Number of negative volume cells:\s*(\d+)'),
                determinants=get(r'Cells with small determinant.*number of cells:\s*(\d+)'),
                concave=get(r'Concave cells.*number of cells:\s*(\d+)'),
                failed=get(r'Failed (\d+) mesh checks'),meshOK='Mesh OK.' in text)

def main():
    d=Path('sweepCase')
    meta=json.loads((d/'split32.json').read_text())
    hybrid=stats((d/'log.checkMesh').read_text())
    core=stats(Path('core32/log.checkMesh').read_text())
    same=core['cells']==core['tetrahedra']==meta['coreTets']==hybrid['tetrahedra'] and hybrid['prisms']>0 and core['prisms']==0
    result=dict(core=core,hybrid=hybrid,matchedCounts=same,probeOnly=True,fullVehicle=False,
        note='Identical tetrahedra. The cut interface changes from internal to boundary, so determinant counts cannot simply be subtracted.')
    print('GMSH32',result)
    (d/'comparison32.json').write_text(json.dumps(result,indent=2))
    if not same or any(q['failed'] or not q['meshOK'] for q in (core,hybrid)):raise SystemExit('Gmsh diagnostic rejected')
if __name__=='__main__':main()

