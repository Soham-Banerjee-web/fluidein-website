"""Run one real step in a separate process before permitting a longer transient."""
from pathlib import Path
import json,sys,re
def parse(root):
    p=json.loads((root/'pilot.json').read_text())
    log=(root/'log.prefix').read_text()
    def last(name):
        return int(re.findall(r'(?m)^\s*'+name+r'\s*:\s*(\d+)',log)[-1])
    counts={k:last(k) for k in ('calculated','interpolated','hole')}
    n=p['cells'];bg=p['backgroundCells']
    uncounted=n-sum(counts.values())
    hit=re.findall(r'voxels:\(\s*(\d+)\s+(\d+)\s+(\d+)\s*\)',log)
    ok=bool(len(hit)>=2 and (not p['divisions'] or all(list(map(int,v))==p['divisions'] for v in hit)))
    passed=bool(ok and re.search(r'(?m)^End\s*$',log) and not uncounted and counts['calculated']>.6*bg and 0<counts['hole']<.3*bg and counts['interpolated']>0)
    q=dict(p,**counts,unaccounted=uncounted,searchBoxes=hit[:2],searchApplied=ok,firstStepPassed=passed)
    (root/'preflight31.json').write_text(json.dumps(q,indent=2))
    print('PREFLIGHT31',json.dumps(q))
    if not passed:raise SystemExit('Rejected before extended transient')
if __name__=='__main__':parse(Path('fin30'))