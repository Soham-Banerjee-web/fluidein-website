"""Recompute individual histories and block missing, mixed or failed cases."""
from pathlib import Path
import sys,json
from gate32 import read,require
from grid35 import SETS
from audit35 import review

def collect(folder,level=1):
    records={};expected={f'{k}-{mode}-{level}' for k in SETS for mode in ['sweep','flow']}
    for k in sorted(expected):
        p=folder/('result35-'+k)
        try:
            original=read(p/'audit35.json')
            current=review(p)
            require(f"{current['kind']}-{current['mode']}-{read(p/'case35.json')['refine']}"==k,'Mismatched test name')
            require(current['checks']==original['checks'] and current['passed']==original['passed'] and
                    current['digest']==original['digest'],'Earlier report changed')
            records[k]=current
        except (KeyError,FileNotFoundError,ValueError,IndexError,OSError,TypeError) as exc:
            records[k]=dict(passed=False,error=str(exc))
    bad=[k for k,v in records.items() if not v['passed']]
    for name in SETS:
        pair=[records[f'{name}-{mode}-{level}'] for mode in ['sweep','flow']]
        if all(x['passed'] for x in pair) and pair[0]['digest']!=pair[1]['digest']:bad.append(name+'-geometry')
    return dict(passed=not bad,failed=bad,cases=records,solverQualified=False,
                scope='Local moving benchmark only. A positive result is a prerequisite to separate production commissioning.')

if __name__=='__main__':
    result=collect(Path(sys.argv[1]),int(sys.argv[2]) if len(sys.argv)>2 else 1)
    Path('review35.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    print('REVIEW35',len(result['cases']),'failures',result['failed'])
    require(result['passed'],'Moving benchmark is not commissioned')
