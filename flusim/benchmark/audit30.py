"""Reject implausible overset coverage even when the solver exits normally."""
import json,re,math
from pathlib import Path
def audit(root):
    meta=json.loads((root/'pilot.json').read_text())
    log=(root/'log.solve').read_text()
    series=lambda name:list(map(int,re.findall(r'(?m)^\s*'+name+r'\s*:\s*(\d+)',log)))
    calc,inter,holes=map(series,['calculated','interpolated','hole'])
    flux=[float(v) for v in re.findall(r'global = ([^,]+), cumulative',log)]
    file=root/'postProcessing/loads/0/force.dat'
    loads=[[float(x) for x in l.replace('(',' ').replace(')',' ').split()] for l in file.read_text().splitlines() if l.strip() and not l.startswith('#')]
    active=bool(len(calc)==len(inter)==len(holes)>=2 and all(c+i+h==meta['cells'] and c>.6*meta['backgroundCells'] and i>0 and 0<h<.3*meta['backgroundCells'] for c,i,h in zip(calc,inter,holes)))
    finite=len(loads)>=8 and all(len(row)>=4 and all(map(math.isfinite,row)) for row in loads)
    continuity=bool(flux and all(math.isfinite(x) and abs(x)<1e-5 for x in flux))
    clean=not re.search(r'FOAM FATAL|orphan(s| cells)?\s*:\s*[1-9]|\b(nan|inf)\b',log,re.I)
    passed=bool(active and finite and continuity and clean and re.search(r'(?m)^End\s*$',log) and len(re.findall('(?m)^Time = ',log))>=8)
    report=dict(meta,unaccountedCells=[meta["cells"]-c-i-h for c,i,h in zip(calc,inter,holes)],calculated=calc,interpolated=inter,holes=holes,coveragePlausible=active,finiteLoads=finite,globalContinuity=flux,smokePassed=passed,donorAuditComplete=False,performanceQualified=False)
    (root/'audit30.json').write_text(json.dumps(report,indent=2))
    if not passed:raise SystemExit('Overset startup rejected')
if __name__=='__main__':audit(Path('fin30'))
