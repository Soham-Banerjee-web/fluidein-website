"""Start the fine clock from the verified coarse-clock fields at 30 ms."""
from pathlib import Path
import re, json, math, shutil
import segment13 as seg

PARENT='03e05c750cda36d7194648b86f8096ed3ea921e09a12d49f0e055dc74a64273d'

def branch(c):
    state=seg.read(c/seg.STATE)
    seg.need(state['sha256']==PARENT and len(state['segments'])==1 and not state['complete'],'Wrong parent')
    seg.verify(c,state)
    old=state['segments'][0]
    seg.need(seg.near(old['end'],.03) and old['index']==382,'Unexpected parent clock')
    p=c/'condition.json'
    m=seg.read(p)
    t=m['timing']
    seg.need((m['grid'],m['pose'],m['divisor'],m['stage'])==('pilot','selected',1,'full')
             and t['maxCo']==.55 and t['maxDeltaT']==.00078125,'Wrong case')
    original=c/seg.HIST/'controlDict.initial'
    archive=c/seg.HIST/'parent13'
    archive.mkdir()
    for f in [p,c/seg.STATE,original]:
        shutil.copyfile(f,archive/f.name)
    m['divisor']=2
    t['stepsPerPass']*=2
    for k in ['maxCo','maxDeltaT']: t[k]/=2
    t['minimumSteps']=math.ceil(t['end']/t['maxDeltaT']-1e-7)
    m['numerics']['maxStepUsed']=.99*t['maxDeltaT']
    # Check the parent clock against the smaller absolute step cap as well.
    _,observed=seg.clock(c/seg.HIST/'1',dict(end=0.,index=0),old['end'],t['maxDeltaT'])
    seg.need(observed==old,'Parent clock check failed')
    s=original.read_text()
    for k,val in [('maxCo',t['maxCo']),('maxDeltaT',m['numerics']['maxStepUsed']),('deltaT',t['maxDeltaT']/100)]:
        s,n=re.subn('(?m)^'+k+r'\s+[^;]+;',k+' '+format(val,'.14g')+';',s)
        seg.need(n==1,'Invalid clock control')
    seg.atomic(original,s)
    state['commonStart']=m['commonStart']=dict(parentDigest=PARENT,parentJob=163758510856,
        sharedThroughSeconds=old['end'],maxCoTargetBefore=.55,maxCoTargetAfter=.275)
    seg.atomic(p,json.dumps(m,indent=2))
    state['sha256']=seg.digest(seg.payload(c,state),c)
    seg.atomic(c/seg.STATE,json.dumps(state,indent=2))
    seg.verify(c,state)
    print('Matched spin-up through 0.030 s, unchanged fields. Fine clock from step 383.')

if __name__=='__main__': branch(Path('sweepCase'))
