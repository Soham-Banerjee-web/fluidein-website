"""Replay the compact, published history without trusting a CI success or saved maxima."""
import csv,hashlib,json,sys
from pathlib import Path
import numpy as np
from archive35 import expected
from gate32 import read,require
from case35 import plan
from audit35 import LIMITS,clock
from grid35 import SETS

def equal(a,b):
    return bool(np.allclose(a,b,rtol=2.e-9,atol=2.e-12))

def check(root=Path('.'),partial=False):
    evidence=read(root/'evidence35.json')
    inputs=read(root/'sources35.json')
    require(evidence['partial']==partial and not evidence['passed'] and not evidence['solverQualified'] and
            not evidence['fullVehicleStarted'] and evidence['limits']==LIMITS,'Scope or thresholds changed')
    if not partial:require(set(inputs)==expected(),'Missing case')
    labels={Path(folder).name[9:]+('-paired' if folder.startswith('paired35/') else ''):v for folder,v in inputs.items()}
    require(set(evidence['records'])==set(labels),'Missing summary')
    ledgers={}
    for name,ref in evidence['files'].items():
        require(name in ('motion35.csv','control35.csv','components35.csv','courant35.csv','faults35.csv'),'Unknown history')
        file=root/name
        # CI may check out files with a platform-specific line ending.
        require(hashlib.sha256(file.read_bytes().replace(b'\r\n',b'\n')).hexdigest()==ref['sha256'],'History changed '+name)
        grouped={}
        with file.open() as stream:
            rows=list(csv.DictReader(stream))
        require(len(rows)==ref['rows'],'Truncated ledger')
        for row in rows:
            key=row.pop('case')
            require(key in labels,'Unexpected record')
            grouped.setdefault(key,[]).append(row)
        ledgers[name]=grouped
    require(set(ledgers)=={'motion35.csv','control35.csv','components35.csv','courant35.csv','faults35.csv'},'Incomplete tables')
    parent=read(root/'reference35.json')
    for key,r in evidence['records'].items():
        k=r['kind'];mode=r['mode'];level=int(key.split('-')[2]);prescription=plan(k,mode,level)
        require(labels[key]==r['source'] and not r['solverQualified'] and parent['parent']==r['parent'] and
                r['cells']==parent['cuts'][k]['cells'] and r['interpolation']=='cellVolumeWeight','Wrong input '+key)
        require(r['qualityGateAtRun']==r['passed']==all(r['checks'].values()),'False verdict '+key)
        raw=ledgers['motion35.csv'][key];water=prescription['water']
        a={col:np.array([float(row[col]) for row in raw]) for col in raw[0] if raw[0][col]!=''}
        require(all(np.isfinite(arr).all() for arr in a.values()),'Nonfinite update')
        n=prescription['steps'];t=clock(dict(prescription,cells=r['cells']),a)
        require(len(raw)==r['steps']==n and equal(t[-1]-prescription.get('start',0.),r['seconds']),'Bad time scale')
        require(int(sum(a['changed']))==r['changedStates'] and int(sum(a['receivers']))==r['receiverRows'],'Mask mismatch')
        for tag,count in {**r['checksByLayer'],**r['faults']}.items():
            require(count==sum(a[tag]),'Donor totals changed')
        for x,metric in [('weightError','maxWeightError'),('meshCo','peakMeshCo'),('gcl','peakGCL')]:
            require(equal(max(a[x]),r[metric]),'Wrong peak '+metric)
        require(r['checks']['noDonorFaults']==(sum(r['faults'].values())==0),'Invalid coverage status')
        faults=ledgers['faults35.csv'].get(key,[])
        require(len(faults)==sum(r['faults'].values()),'Missing fault rows')
        if faults:
            for j in range(1,n+1):
                require(sum(int(z['step'])==j for z in faults)==sum(a[tag][j-1] for tag in r['faults']),'Inconsistent failure count')
        controls=ledgers['control35.csv'][key]
        require(len(controls)==n*len(SETS[k]),'Control count')
        for name,s in prescription['poses'].items():
            b=[row for row in controls if row['control']==name]
            require([int(x['step']) for x in b]==list(range(1,n+1)),'Control index')
            vec=lambda col:np.array([float(x[col]) for x in b])
            target=s.get('bias',0)+s['amplitude']*np.sin(s['omega']*t)
            require(equal(vec('seconds'),t) and equal(vec('commandDeg'),target) and max(abs(vec('measuredDeg')-target))<1e-7,'Angle changed')
            if water:
                for prefix,field in [('F','force'),('M','moment')]:
                    load=r['flow']['loads'][name][field]
                    array=np.column_stack([vec(prefix+ax+('N' if prefix=='F' else 'Nm')) for ax in 'xyz'])
                    require(equal(np.linalg.norm(array,axis=1).max(),load['peak']) and equal(array[-1],load['last']),'Inconsistent load trace')
            else:require(all(not x['FxN'] for x in b),'Kinematic loads are invalid')
        if not water:continue
        flow=r['flow']
        for name,num,den in [('external','externalNet','throughput'),('interface','interfaceNet','interfaceAbs'),
                    ('wall','wallLeak','throughput'),('momentum','momDefect','momScale'),('localMomentum','momAbs','momScale')]:
            ratio=abs(a[num])/a[den]
            require(equal(ratio.max(),flow[name]['peak']) and equal(ratio.mean(),flow[name]['mean']) and
                    bool(max(ratio)<=LIMITS[name])==r['checks'][name],'Balance mismatch '+name)
        require(equal(max(abs(np.r_[a['globalCorrector1'],a['globalCorrector2']])),flow['maxGlobalContinuity']),'Solver continuity missing')
        require(equal(max(a['solverCoBeforeStep']),flow['linear']['peakCourant']),'Solver Courant mismatch')
        require(bool(flow['maxCo']<=LIMITS['co'] and r['peakMeshCo']<=LIMITS['meshCo'])==r['checks']['timeStep'],'Time-step verdict')
        if r['regionalAvailable']:
            z=ledgers['components35.csv'][key];nz=1+len(SETS[k])
            require(len(z)==nz*n,'Missing region')
            column=lambda k:np.asarray([float(row[k]) for row in z]).reshape(n,nz)
            require(equal(column('net').sum(1),a['interfaceNet']) and equal(column('abs').sum(1),a['interfaceAbs']),'Regional flux mismatch')
            for j,reg in enumerate(('hull',*SETS[k])):
                require(equal(max(abs(column('net')[:,j])/column('abs')[:,j]),r['componentCheck']['peakByRegion'][reg]),'Hidden regional failure')
        if r['coBreakdownAvailable']:
            c=ledgers['courant35.csv'][key]
            require(len(c)==n*6,'Missing Courant extrema')
            surface=np.asarray([float(row['co']) for row in c]).reshape(n,6)[:,1::2].max(1)
            require(equal(a['solverCoBeforeStep'][1:],2*surface[:-1]),'Mismatched operator')
    if not partial:
        faults=ledgers['faults35.csv']
        for mode,rows in faults.items():
            changed=[x for x in rows if x['previousOnChange']!='']
            for x in changed:
                require(x['previousOnChange']!=x['state'] and x['nextOnChange']!=x['state'],'Inconsistent transition ledger')
        for k in ('combined','reversal'):
            require(evidence['records'][k+'-sweep-1']['digest']==evidence['records'][k+'-sweep-2']['digest'],'Changed motion grid')
        require(evidence['records']['elevator-flow-1']['digest']==evidence['records']['elevator-flow-4']['digest'],'Changed flow grid')
    print('Verified',len(labels),'archived cases,',evidence['files']['motion35.csv']['rows'],'updates. Vehicle release blocked.')
    return len(labels)

if __name__=='__main__':check(partial='--partial' in sys.argv)
