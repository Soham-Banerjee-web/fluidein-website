"""Reference frame for the local junction pilot, in metres, seconds and radians."""
from pathlib import Path
import json
import numpy as np

def rotate(x,origin,theta):
    c,s=np.cos(theta),np.sin(theta)
    return (x-origin)@np.array([[c,s,0],[-s,c,0],[0,0,1]])+origin

def model(case,centre):
    m=json.loads((case/'condition.json').read_text())
    job=json.loads((case/'job.json').read_text())
    h=m['hinges']['part_rudder']
    if (not np.allclose(h['axis'],[0.,0.,1.]) or not np.allclose(m['bodyToWind'],np.eye(3))
        or m['condition']['rudderDeg']!=0):
        raise ValueError('Junction requires the undeflected, aligned reference mesh and +z rudder axis')
    pivot=np.asarray(h['pivot'],float)
    if pivot.shape!=(3,) or not np.isfinite(pivot).all():raise ValueError('Missing hinge')
    speed=float(m['condition']['speed'])
    if not all(np.isfinite(v) and v>0 for v in (speed,job['nu'],job['rho'])):
        raise ValueError('Invalid water conditions')
    gap=next(q for q in m['mesh']['gapStudy']['checks'] if set(q['parts'])=={'part_rudder','hull'})
    pt=np.array(gap['witness'][gap['parts'].index('part_rudder')])
    return dict(hingeBodyM=pivot.tolist(),hingeLocalM=(pivot-centre).tolist(),
                rudderWitnessLocalM=(pt-centre).tolist(),neutralStlClearanceM=gap['clearanceM'],
                axis=h['axis'],speed=speed,inflow=[-speed,0.,0.],rho=job['rho'],nu=job['nu'],
                archiveSha256=m['archiveSha256'],hingeSource='condition.json/hinges/part_rudder',
                meshOriginBodyM=centre.tolist())

def probeCells(frame,xy,nx,ny,angle,moving,steps):
    # Nine nearest background columns follow a point on the actual rudder STL.
    # Output uses x-major/y-minor indexing, identical to the cell writer.
    v=xy.reshape(nx+1,ny+1,2)
    centres=(v[1:,1:]+v[:-1,1:]+v[1:,:-1]+v[:-1,:-1]).reshape(-1,2)*.25
    pivot=np.array(frame['hingeLocalM'])
    pt=np.array(frame['rudderWitnessLocalM'])
    rows=[]
    for j in range(1,steps+1):
        yaw=np.deg2rad(angle)+(.5*j*.0001 if moving else 0.)
        r=rotate(pt,pivot,yaw)
        d=np.linalg.norm(centres-r[:2],axis=1)
        ids=np.argsort(d)[:9]
        if d[ids[-1]]>.009:raise ValueError('Unresolved witness neighbourhood')
        rows.append(ids.tolist())
    return rows

def vector(a):
    return '('+' '.join('%.16g'%v for v in a)+')'

