"""Aggregate completed public flow15 artifacts, without extrapolating missing data.

Download the steady-* artifacts to separate directories and run:
  python3 compare_flow15.py <artifact-root> --out summary.json
The original public multipart.zip and benchmark scripts must be beside this file.
"""
import argparse,json,hashlib,math
from pathlib import Path
import flow15,grid_sweep as gs,run,sweep

GRIDS=('standard','fine','finer')
ARCHIVE=Path(__file__).with_name('multipart.zip')

def need(ok,msg):
    if not ok:raise ValueError(msg)

def wake(folder,q,condition):
    meta=json.loads((folder/'condition.json').read_text())
    need(meta['archiveSha256']==q['archiveSha256'] and meta['condition']==condition,
         'Inconsistent case metadata')
    pos=meta['wakePositions']
    need(bool(pos),'Missing wake samples')
    post=folder/'postProcessing/wake'
    n=len(pos);steps=q['point']['iterations']
    vel=run.rows(run.monitor(post,'U'),3*n,steps)
    k=run.rows(run.monitor(post,'k'),n,steps)
    u=[math.fsum(v)/len(v) for v in zip(*vel)]
    ti=[math.sqrt(2*math.fsum(v)/len(v)/3)/condition['speed'] for v in zip(*k)]
    return pos,[u[j:j+3] for j in range(0,3*n,3)],ti

def aggregate(root, selected=None):
    selected=tuple(flow15.FLOWS) if selected is None else tuple(selected)
    need(selected and len(set(selected))==len(selected) and set(selected)<=flow15.FLOWS.keys(),"Invalid flow selection")
    need("oblique-controls" not in selected or "oblique-trim" in selected,"Controls require matched neutral trim")
    job,study,blobs,geom=sweep.read_sweep(ARCHIVE)
    sha=hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()
    verified={};errors={}
    for f in root.rglob('point.json'):
        q=json.loads(f.read_text())
        if q.get('schema')!='flusim.benchmark.steady.v1':continue
        key=(q['flow'],q['grid'])
        if key[0] not in selected:continue
        need(key not in verified and key not in errors,'Duplicate result '+str(key))
        try:
            need(key[0] in flow15.FLOWS and key[1] in GRIDS,'Unknown case')
            need(q['archiveSha256']==sha and q['condition']==flow15.FLOWS[key[0]],'Changed geometry or condition')
            need(q.get('passed') is True and not q['issues'] and q['mesh']['layerPassed'] is True and
                 q['wall']['passed'] is True,'Individual numerical check failed: '+str(q.get('issues')))
            need(q['cells']==q['mesh']['cells'] and q['mesh']['resolution']==key[1] and
                 q['point']['quality']['converged'] is True,'Changed grid or incomplete result')
            verified[key]=(q,wake(f.parent,q,q['condition']))
        except (ValueError,KeyError,FileNotFoundError,TypeError) as e:errors[key]=str(e)
    flows={}
    for name in selected:
        pairs=[]
        for coarse,fine in zip(GRIDS,GRIDS[1:]):
            row=dict(coarse=coarse,fine=fine,passed=False)
            try:
                a,wa=verified[(name,coarse)];b,wb=verified[(name,fine)]
                need(b['cells']>a['cells'],'Mesh count did not increase')
                need(a.get('meshFamily','edge-fin')==b.get('meshFamily','edge-fin')
                     and a.get('retryProfile','original')==b.get('retryProfile','original'),
                     'Different mesh families or prism recipes; repeat on a consistent family')
                if a.get('meshFamily') in ('balanced16','adaptive17','adaptive18','adaptive19','hybrid20'):
                    need(all(b['mesh']['patchTargets'][p]['cell']<t['cell']
                             for p,t in a['mesh']['patchTargets'].items()),'Local wall spacing did not decrease')
                neutral=None
                if name=='oblique-controls':
                    neutral=tuple(verified[('oblique-trim',g)][0]['point'] for g in (coarse,fine))
                loads=gs.evaluate_point(a['point'],b['point'],study['parts'],neutral)
                need(wa[0]==wb[0],'Wake probe positions changed')
                speed=b['condition']['speed']
                d=max(math.dist(u,v)/speed for u,v in zip(wa[1],wb[1]))
                ti=max(abs(u-v) for u,v in zip(wa[2],wb[2]))
                row.update(loads=loads,maxWakeVelocityChange=d,maxTIChange=ti,
                           passed=(loads['pass'] and d<=.02 and ti<=.01))
            except (ValueError,KeyError,TypeError) as e:row['reason']=str(e)
            pairs.append(row)
        flows[name]=dict(condition=flow15.FLOWS[name],pairs=pairs,
                      spatialScreenPassed=all(x['passed'] for x in pairs),
                      cells={g:verified[(name,g)][0]['cells'] for g in GRIDS if (name,g) in verified},
                      finalNumericalReference=verified[(name,'finer')][0]['point'] if
                          all(x['passed'] for x in pairs) else None)
    return dict(schema='flusim.benchmark.review.v1',archiveSha256=sha,
          scope='Steady fixed-body numerical reference only; no transient or experimental validation',
          planned=3*len(selected),individualPassed=len(verified),
          missing=[list((n,g)) for n in selected for g in GRIDS if (n,g) not in verified and (n,g) not in errors],
          rejected=[dict(flow=n,grid=g,reason=e) for (n,g),e in errors.items()],
          flows=flows,allSpatialChecksPassed=all(f['spatialScreenPassed'] for f in flows.values()))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('root',type=Path);p.add_argument('--out',required=True,type=Path)
    p.add_argument('--flows',nargs='+',choices=tuple(flow15.FLOWS),help='Explicit study subset')
    a=p.parse_args()
    q=aggregate(a.root,a.flows)
    with a.out.open('x',encoding='utf8') as f:json.dump(q,f,allow_nan=False,indent=2)
    print('Numerical reference study:',q['individualPassed'],'of',q['planned'],
          'allSpatialChecksPassed:',q['allSpatialChecksPassed'])
    if not q['allSpatialChecksPassed']:raise SystemExit(2)

