"""Rebuild a compact, non-qualifying archive from the January 2027 Actions results."""
from pathlib import Path
import csv,hashlib,json,re,zipfile,sys
import numpy as np
from audit35 import columns,review,require,read,LIMITS
from review35 import profiles

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def fmt(x):return format(x,'.12g') if isinstance(x,(float,np.floating)) else x

def expected():
    wanted={'raw35/result35-'+k+'-'+mode+'-1' for k,mode in profiles()}
    wanted.add('paired35/result35-rudder-flow-1')
    wanted.update('raw35/result35-'+k+'-'+mode+'-1' for k in ('rudder','port') for mode in ('corrected','extra'))
    wanted.update('raw35/result35-elevator-quarter-'+str(r) for r in (1,4))
    wanted.update('raw35/result35-combined-crossing-'+str(r) for r in (1,2))
    wanted.update(('raw35/result35-combined-sweep-2','raw35/result35-reversal-sweep-2','raw35/result35-elevator-flow-4'))
    return wanted

def export(sources,partial=False):
    require(set(sources)<=expected() and (partial or set(sources)==expected()),'Wrong inventory')
    histories={};results={};keys=[]
    poseRows=[];stateRows=[];balances=[];peakRows=[];archive={};faultRows=[]
    for folder,src in sorted(sources.items()):
        p=Path(folder)
        label=p.name[9:]+('-paired' if p.parent.name=='paired35' else '')
        z=Path(str(src['id'])+'.zip')
        require(sha(z)==src['zipSha256'],'Changed artifact '+label)
        with zipfile.ZipFile(z) as bundle:
            for k in bundle.namelist():
                if k.endswith('/'):continue
                require((p/k).read_bytes()==bundle.read(k),'Trace changed '+str(p/k))
        q=read(p/'case35.json')
        require(p.name==f"result35-{q['kind']}-{q['mode']}-{q['refine']}",'Mislabelled job')
        original=read(p/'audit35.json')
        # Preserve the as-run result. The early runs predate the zone and Courant
        # ledgers and cannot satisfy the stricter current production review.
        r=review(p,extended='regionalFlux' in original.get('checks',{}))
        require(r['checks']==original['checks'] and r['digest']==original['digest'] and
                r['passed']==original['passed'],'Result changed when replaying '+label)
        r.update(source=src,sha256={f:sha(p/f) for f in ['log.solve','log.mesh','live35.csv','positions35.csv','cells35.csv','case35.json']},
                 scope=q['scope'],interpolation='cellVolumeWeight')
        r['regionalAvailable']='componentCheck' in r and q['water']
        r['coBreakdownAvailable']=(p/'courant35.csv').is_file()
        r['regionalWithinLimit']=(max(r['componentCheck']['peakByRegion'].values())<=LIMITS['interface'] if r['regionalAvailable'] else None)
        r['qualityGateAtRun']=r['passed']
        r.pop('limits')
        results[label]=r
        log=(p/'log.solve').read_text()
        a=columns(p/'live35.csv');histories[label]=a
        n=len(a['step'])
        if not keys:keys=list(a)
        require(keys==list(a),'Mismatched columns')
        reported=[float(v) for v in re.findall(r'Courant Number mean: .*?max:\s+(\S+)',log)]
        if q['water']:
            require(len(reported)==n+1,'Unexpected solver clock/co relationship')
            cont=np.asarray([float(x) for x in re.findall(r'global = ([^,]+), cumulative',log)]).reshape(n,2)
        for i in range(n):
            stateRows.append([label,*[a[k][i] for k in keys],*([reported[i+1],*cont[i]] if q['water'] else ['','',''])])
        pos=columns(p/'positions35.csv')
        for j,(name,prescription) in enumerate(q['poses'].items(),1):
            ref=q['markers'][name]
            v=np.asarray(ref['neutral'])-ref['pivot']
            axis=np.asarray(ref['axis']);u=v-axis*(axis@v);w=np.cross(axis,u)
            xyz=np.column_stack([pos[k][pos['zone']==j] for k in 'xyz'])-ref['pivot']
            ang=np.rad2deg(np.arctan2(xyz@w,xyz@u))
            cmd=prescription.get('bias',0)+prescription['amplitude']*np.sin(prescription['omega']*a['t'])
            force=[]
            if q['water']:
                for var in ('force','moment'):
                    lines=(p/'postProcessing'/(name+'Load')/'0'/(var+'.dat')).read_text().splitlines()
                    force.append(np.array([[float(x) for x in line.replace('(',' ').replace(')',' ').split()[1:4]] for line in lines if line and not line.startswith('#')]))
                force=np.hstack(force)
                for key,x in [('force',force[:,:3]),('moment',force[:,3:])]:
                    y=r['flow']['loads'][name][key]
                    dj=np.r_[0.,np.linalg.norm(np.diff(x,axis=0),axis=1)]
                    changed=a['changed']>0
                    y['maxStepChange']=float(max(dj))
                    y['changeOnSwitch']=float(max(dj[changed])) if changed.any() else None
            for i in range(n):
                poseRows.append([label,i+1,a['t'][i],name,cmd[i],ang[i],*(force[i] if q['water'] else ['']*6)])
        with np.load(p/'parent35.npz') as data:ids=data['ids']
        transitions={}
        if (p/'switches35.csv').is_file():
            for row in csv.DictReader((p/'switches35.csv').open()):
                transitions[(int(row['step']),int(row['cell']))]=row
        for row in csv.DictReader((p/'cells35.csv').open()):
            j=int(row['step']);cell=int(row['cell']);host=int(row['host'])
            part=next((name for name,(lo,hi) in q['ranges'].items() if lo<=host<hi),'none')
            prev=transitions.get((j,cell),{}).get('from','')
            after=transitions.get((j+1,cell),{}).get('to','')
            faultRows.append([label,j,row['t'],row['reason'],cell,int(ids[cell]),row['region'],row['layer'],prev,
                   row['state'],after,host,int(ids[host]) if host>=0 else '',part,row['x'],row['y'],row['z']])
        for file,target in [('balance35.csv',balances),('courant35.csv',peakRows)]:
            if not (p/file).is_file():continue
            b=columns(p/file)
            if not target:target.append(['case',*b]+(['parentCell'] if 'cell' in b else []))
            for ix in range(len(b['step'])):
                target.append([label,*[v[ix] for v in b.values()]]+([int(ids[int(b['cell'][ix])])] if 'cell' in b else []))
            if file=='courant35.csv':
                observed=np.array(reported[2:])
                estimate=b['co'].reshape(n,6)[:,1::2].max(1)*2
                r['coComparison']=dict(pairs=n-1,peakAbsoluteDifference=float(max(abs(estimate[:-1]-observed))),
                   lastProjected=float(estimate[-1]),peakProjected=float(max(estimate)))
    if not partial:
        require(np.array_equal(histories['rudder-flow-1']['step'],histories['rudder-flow-1-paired']['step']),'Failed reproduction')
        require(results['rudder-flow-1']['sha256']['live35.csv']==results['rudder-flow-1-paired']['sha256']['live35.csv'],'Different repeated monitor')
        for k,mode in profiles():
            if mode in ('flow','fixed','repeat'):
                require(results[k+'-'+mode+'-1']['digest']==results[k+'-sweep-1']['digest'],'Wrong case geometry '+k)
        for name in ('combined','reversal'):
            require(results[name+'-sweep-2']['digest']==results[name+'-sweep-1']['digest'],'Refined sweep changed grid')
        require(results['elevator-flow-4']['digest']==results['elevator-flow-1']['digest'],'Refined elevator changed grid')
        require(results['combined-crossing-1']['digest']==results['combined-crossing-2']['digest']==results['combined-sweep-1']['digest'],'Changed crossing geometry')
        for name in ['rudder','port']:
            for mode in ['corrected','extra']:
                require(results[name+'-'+mode+'-1']['digest']==results[name+'-flow-1']['digest'],'Inconsistent pressure test')
        require(results['elevator-quarter-1']['digest']==results['elevator-quarter-4']['digest']==results['elevator-flow-1']['digest'],'Changed time test mesh')
    def save(name,rows):
        if not rows:return
        with Path(name).open('w',newline='') as stream:
            writer=csv.writer(stream,lineterminator='\n')
            writer.writerows([fmt(x) for x in row] for row in rows)
        archive[name]=dict(rows=len(rows)-1,sha256=sha(Path(name)))
    save('motion35.csv',[['case',*keys,'solverCoBeforeStep','globalCorrector1','globalCorrector2']]+stateRows)
    save('control35.csv',[['case','step','seconds','control','commandDeg','measuredDeg','FxN','FyN','FzN','MxNm','MyNm','MzNm']]+poseRows)
    save('components35.csv',balances)
    save('faults35.csv',[['case','step','time','reason','cell','parentCell','region','expectedLayer','previousOnChange','state','nextOnChange','host','parentHost','hostRegion','x','y','z']]+faultRows)
    save('courant35.csv',peakRows)
    info=dict(schema=1,passed=not partial and all(x['passed'] for x in results.values()),solverQualified=False,fullVehicleStarted=False,limits=LIMITS,
              partial=partial,files=archive,records=results,reference='reference35.json',
              note='As-run acceptance preserved. Missing additional ledgers cannot qualify a production run. All water loads are startup diagnostics.')
    Path('evidence35.json').write_text(json.dumps(info,allow_nan=False,separators=(',',':'))+'\n')
    print('Replayed',len(results),'jobs and',len(stateRows),'updates')
    print({name:f['rows'] for name,f in archive.items()})

if __name__=='__main__':export(read(Path('sources35.json')),'--partial' in sys.argv)
