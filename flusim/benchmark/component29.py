from pathlib import Path
import sys,json,re
import gap29,body29,junction29,component28,conforming20
def build(case,kind,n):
    plan=component28.route(case)
    if kind=='gap':gap29.gapmesh(case,n)
    elif kind=='junction':junction29.generate(case,n)
    elif kind in plan and plan[kind]['method'] in ('hull-O','section-C'):
        body29.generate(case,n,24 if kind=='hull' else (3 if kind in ('part_rudder','part_elevator') else 6),kind)
    else:raise ValueError('Unsupported component')
def assess(case,kind,n):
    log=(case/'log.checkMesh').read_text()
    def read(p):return float(re.search(p,log)[1])
    angle=read(r'non-orthogonality Max:\s*([.eE+\d-]+)')
    det=read(r'Cell determinant .*?minimum:\s*([.eE+\d-]+)')
    skew=read(r'Max skewness =\s*([.eE+\d-]+)')
    inverted=len(re.findall('Inverting hex',(case/'log.gmshToFoam').read_text()))
    passed=bool('Mesh OK.' in log and 'Failed ' not in log and angle<65 and det>.001 and skew<4 and not inverted and re.search(r'Number of regions:\s+1\b',log))
    (case/'component29.json').write_text(json.dumps(dict(component=kind,n=n,maxAngle=angle,minimumDeterminant=det,maxSkew=skew,inverted=inverted,passed=passed,fullVehicle=False),indent=2))
    if not passed:raise SystemExit('Native qualification failed')
if __name__=='__main__':
    action,c,k,n=sys.argv[1:];c=Path(c)
    if action=='build':build(c,k,int(n))
    elif action=='patch':conforming20.patch(c)
    else:assess(c,k,int(n))
