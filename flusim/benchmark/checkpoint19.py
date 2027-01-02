"""A continuation is successful only with a verified checkpoint or accepted final evidence."""
import json,sys,os
from pathlib import Path
import flow15,study13
def proof(root,flow,grid):
    p=list(root.rglob('point.json'))
    if len(p)!=1:raise ValueError('No unique final point evidence')
    q=json.loads(p[0].read_text())
    if q.get('schema')!='flusim.benchmark.steady.v1' or q.get('flow')!=flow or q.get('grid')!=grid or q.get('archiveSha256')!=study13.ARCHIVE or q.get('condition')!=flow15.FLOWS[flow]:
        raise ValueError('Wrong benchmark identity')
    if q.get('passed') is not True or q.get('issues') or q.get('mesh',{}).get('layerPassed') is not True or q.get('wall',{}).get('passed') is not True or q.get('point',{}).get('quality',{}).get('converged') is not True:
        raise ValueError('Unqualified final result')
    state=json.loads((p[0].parent/'steady16.json').read_text())
    if state.get('complete') is not True or state.get('end')!=q['point']['iterations']:
        raise ValueError('Incomplete terminal state')
    return q
if __name__=='__main__':
    proof(Path(sys.argv[1]),os.environ['FLOW'],os.environ['GRID'])
    print('Accepted previously finished case; no new CFD started')
