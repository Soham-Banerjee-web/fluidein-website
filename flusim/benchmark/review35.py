"""Re-evaluate all checks using same-run artifacts, including failed histories."""
from pathlib import Path
import sys,json,os
from gate32 import read,require
from grid35 import SETS,E
from case35 import plan
from audit35 import review

def profiles():
    pairs=[(k,mode) for k in SETS for mode in ('sweep','flow')]
    pairs+=[('rudder','fixed'),('rudder','repeat'),('port','repeat')]
    pairs+=[(k,'deflected') for k,parts in SETS.items() if len(parts)==1]
    return pairs

def sampling(kind,mode,level=1):
    """Choose a clock before the run. Never discard an out-of-limit update."""
    require(level in (1,2,4),'Invalid level')
    if mode=='sweep':
        # The bound |delta theta| <= max(|theta'|)*dt holds for these sines.
        for ref in (1,2,4):
            p=plan(kind,mode,ref)
            bound=max(abs(z['amplitude']*z['omega'])*p['dt'] for z in p['poses'].values())
            if ref>=level and bound<=1.:return ref
        raise ValueError('Angular increment exceeds one degree')
    if E in SETS[kind] and mode in ('flow','deflected','stroke'):
        return 4
    return level

def test_id(k,mode,level=1):
    return f'{k}-{mode}-{sampling(k,mode,level)}'

def matrix(level=1):
    return [dict(part=k,stage=m,refine=sampling(k,m,level)) for k,m in profiles()]

def release(records,level=1):
    # A geometric sweep and a small oscillation alone cannot demonstrate
    # full-angle water loads or pressure behaviour at stencil handovers.
    for k in SETS:
        stem=test_id(k,'stroke',level)
        trial=records.get(stem,{})
        ref=records.get(test_id(k,'sweep',level),{})
        if not (trial.get('passed') and ref.get('passed') and trial.get('mode')=='stroke' and
                trial.get('digest')==ref.get('digest') and trial.get('diagnostics',{}).get('switchSamples',0)>0 and
                trial.get('flow') and trial.get('componentCheck') and set(trial.get('motion',{}))==set(SETS[k])):return False
        if any(r['minDeg']> -4.999 or r['maxDeg']<4.999 or r['reversals']<2 for r in trial['motion'].values()):return False
    return True

def collect(folder,level=1,extended=True):
    require(level in (1,2,4),'Invalid level')
    expected={test_id(k,m,level) for k,m in profiles()}
    if list(folder.glob('result35-*-stroke-*')):
        expected.update(test_id(k,'stroke',level) for k in SETS)
    records={}
    for k in sorted(expected):
        p=folder/('result35-'+k)
        try:
            original=read(p/'audit35.json')
            current=review(p,extended=extended)
            require(f"{current['kind']}-{current['mode']}-{read(p/'case35.json')['refine']}"==k,'Mismatched test name')
            require(current['checks']==original['checks'] and current['passed']==original['passed'] and
                    current['digest']==original['digest'],'Earlier report changed')
            records[k]=current
        except (KeyError,FileNotFoundError,ValueError,IndexError,OSError,TypeError) as exc:
            records[k]=dict(passed=False,error=str(exc))
    bad=[k for k,v in records.items() if not v['passed']]
    for name in SETS:
        pair=[records[test_id(name,mode,level)] for mode in ['sweep','flow']]
        if name in ('port','rudder'):pair.append(records[f'{name}-repeat-{level}'])
        if name=='rudder':pair.append(records[f'rudder-fixed-{level}'])
        if len({x['digest'] for x in pair if 'digest' in x})>1:bad.append(name+'-geometry')
        if len(SETS[name])==1 and records[test_id(name,'deflected',level)].get('digest')==pair[0].get('digest') and 'digest' in pair[0]:
            bad.append(name+'-unrotated')
    ready=extended and not bad and release(records,level)
    return dict(passed=not bad,failed=bad,cases=records,solverQualified=False,
                allowFullCommissioning=ready,
                scope='Local tests only. A full loaded stroke and separate production commissioning are required for vehicle loads.')

if __name__=='__main__':
    result=collect(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 1)
    Path('review35.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    if 'GITHUB_OUTPUT' in os.environ:
        with open(os.environ['GITHUB_OUTPUT'],'a') as f:
            print('eligible='+str(result['allowFullCommissioning']).lower(),file=f)
    print('REVIEW35',len(result['cases']),'failures',result['failed'],'eligible',result['allowFullCommissioning'])
    require(result['passed'],'Moving benchmark is not commissioned')
