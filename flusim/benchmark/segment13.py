"""Continue one static-mesh v2606 MPI case. Run on the host around each clean MPI invocation."""
import argparse
import hashlib
import json
import math
import re
import shutil
import tarfile
from pathlib import Path

STATE = 'checkpoint13.json'
LOG = 'log.pimpleFoam'
HIST = 'history13'
STOP = 'STOP13'
ABORT = """
    STOP13
    {
        type abort;
        libs ("libutilityFunctionObjects.so");
        action writeNow;
    }"""


def need(ok, why):
    if not ok:
        raise ValueError(why)


def near(a,b):
    return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-11)


def read(p):
    return json.loads(p.read_text())


def atomic(p, data):
    tmp = p.with_name(p.name+'.new')
    tmp.write_text(data)
    tmp.replace(p)


def digest(paths,case):
    h = hashlib.sha256()
    for p in sorted(paths,key=lambda path:path.relative_to(case).parts):
        need(p.is_file() and not p.is_symlink() and p.stat().st_size, 'Missing or empty '+str(p))
        h.update(p.relative_to(case).as_posix().encode()+b'\0')
        h.update(str(p.stat().st_size).encode()+b'\0')
        with p.open('rb') as f:
            for part in iter(lambda:f.read(1024*1024),b''):
                h.update(part)
    return h.hexdigest()


def files(d):
    return (f for f in d.rglob('*') if f.is_file())


def ranks(case):
    n = int(entry((case/'system/decomposeParDict').read_text(),'numberOfSubdomains'))
    r = [case/('processor'+str(i)) for i in range(n)]
    need(n>0 and set(r)==set(case.glob('processor[0-9]*')), 'Changed processor count or incomplete decomposed case')
    return r


def entry(text,key):
    found = re.findall(r'\b'+key+r'\s+([^;\s]+)\s*;',text)
    need(len(found)==1,'Missing or ambiguous '+key)
    return found[0].strip('"')


def restart(case, last):
    """Enforce actual time, index, preceding dt, and backward history on every rank."""
    paths = []
    for rank in ranks(case):
        dirs = [d for d in rank.iterdir() if d.is_dir() and re.fullmatch(r'[0-9.eE+-]+',d.name)]
        d = max(dirs,key=lambda x:float(x.name))
        need(near(float(d.name),last['end']), 'Latest time differs on '+str(rank))
        t = (d/'uniform/time').read_text()
        need(int(entry(t,'index'))==last['index'] and
             near(float(entry(t,'value')),last['end']) and
             near(float(entry(t,'deltaT')),last['dt']) and
             near(float(entry(t,'deltaT0')),last['dt0']), 'Restart clock mismatch in '+str(rank))
        for name in ('p','U','U_0','phi','phi_0','k','k_0','omega','omega_0','nut'):
            need((d/name).is_file() and (d/name).stat().st_size>0, 'Missing restart field '+str(d/name))
        base = rank/'constant'
        need((base/'polyMesh/points').is_file(), 'Missing decomposed mesh')
        paths += [base,d]
    return paths


def restart_precision(case,last):
    """Match the existing checkpoint directory's precision on all ranks."""
    names=set()
    for rank in ranks(case):
        dirs=[d for d in rank.iterdir() if d.is_dir() and re.fullmatch(r'[0-9.eE+-]+',d.name)]
        need(bool(dirs),'No restart time')
        names.add(max(dirs,key=lambda x:float(x.name)).name)
    need(len(names)==1,'Ranks have inconsistent time directory names')
    name=names.pop()
    need(near(float(name),last['end']),'Restart time differs')
    # The log's rotor timestamp is rounded independently of the actual
    # binary checkpoint. latestTime reads the directory name, not the log.
    # Verify clock agreement first; reproduce the directory's exact spelling.
    choices=[n for n in range(1,18) if format(float(name),f'.{n}g')==name]
    need(bool(choices),'Cannot reproduce restart directory '+name)
    return max(choices)


def definition(case):
    paths = [case/k for k in ('condition.json','input.json') if (case/k).is_file()]
    need(len(paths)==1, 'Require exactly one case description')
    return paths[0]


def metadata(case):
    path = definition(case)
    cfg = read(path)
    if path.name=='condition.json':
        return cfg
    need(cfg['model']=='rotor' and cfg['source'], 'Expected an isolated rotating source')
    n = len(cfg['rOverR'])*len(cfg['xOverD'])
    need(n>0, 'No wake stations')
    return dict(timing=cfg['clock'],vpStations=n)


def payload(case, state):
    dirs = [case/k for k in ('0','system','constant',HIST)] + restart(case,state['segments'][-1])
    return [p for d in dirs for p in files(d)] + [definition(case),*case.glob('log.*')]


def verify(case,state):
    paths = payload(case,state)
    need(digest(paths,case)==state['sha256'],'Checkpoint contents changed')
    return paths


def begin(case,until=None):
    need(not any((case/p).exists() for p in (LOG,'postProcessing','pending13.json',STOP)),
         'New segment requires a clean working case')
    meta = metadata(case)
    cfg = meta['timing']
    control = case/'system/controlDict'
    base = case/HIST/'controlDict.initial'
    start = 0.
    precision = 17
    if (case/STATE).exists():
        state = read(case/STATE)
        need(not state['complete'], 'Already finished')
        verify(case,state)
        start = state['segments'][-1]['end']
        precision = restart_precision(case,state['segments'][-1])
    else:
        need(not (case/HIST).exists(),'Stale segment data')
        base.parent.mkdir()
        shutil.copyfile(control,base)
    end = cfg['end'] if until is None else until
    need(0<=start<end<=cfg['end'], 'Invalid physical endpoint')
    if 'vpStations' in meta:
        steps=(end-start)/cfg['maxDeltaT']
        need(round(steps)>0 and near(steps,round(steps)), 'Stop must match the fixed timestep')
    s = base.read_text()
    for k,v in dict(startFrom='latestTime',stopAt='endTime',endTime=format(end,'.16g'),
                    writeControl='timeStep' if 'vpStations' in meta else 'adjustableRunTime',
                    writeInterval=round(steps) if 'vpStations' in meta else format(end-start,'.16g'),
                    writeFormat='binary',timePrecision=precision,writePrecision=17).items():
        s,n = re.subn(r'(?m)^'+k+r'[ \t]+[^;]+;',f'{k} {v};',s)
        need(n==1, 'Missing top-level '+k)
    s,n = re.subn(r'(?m)^functions\s*\{',lambda m:m[0]+ABORT,s)
    need(n==1, 'Missing function objects')
    atomic(control,s)
    atomic(case/'pending13.json',json.dumps(dict(start=start,target=end,control=digest([control],case))))
    print('SEGMENT13 start',start,'target',end)


def clock(root, previous, target, limit):
    times = []
    i, t, dt = previous['index'], previous['end'], previous.get('dt')
    line0 = None
    ended = False
    elapsed = 0
    with (root/LOG).open(errors='replace') as stream:
        for line in stream:
            if line.strip()=='End':
                ended = True
            if 'ClockTime = ' in line:
                m = re.search(r'ClockTime = ([0-9.]+) s',line)
                if m: elapsed=float(m[1])
            if re.match(r'^Time\s*=',line):
                need(not ended and (not times or line0), 'Missing source or duplicate solver end')
                times.append(float(line.split('=')[1]))
                line0 = None
            elif line.lstrip().startswith('FLUSIM_ROTOR '):
                row = line.split()
                need(times and len(row)==14 and not ended,'Invalid rotor record')
                if line0:
                    need(row==line0,'Changed rotor call within a step')
                    continue
                index, now, step = int(row[1]),float(row[2]),float(row[3])
                need(index==i+1 and 0<step<=limit*(1+1.e-6) and now>t and
                     near(now,times[-1]) and near(now-t,step), 'Gap or overlap in PIMPLE clock')
                i,t,dt0,dt,line0 = index,now,dt,step,row
    need(ended and line0 and dt0 and (t<target or near(t,target)), 'Incomplete or overshot segment')
    return times,dict(start=previous['end'],end=t,steps=len(times),index=i,dt=dt,dt0=dt0,wallSeconds=elapsed)


def monitors(root,meta,times):
    """Every monitor must contain exactly one record per physical step (one per patch for y+)."""
    post = root/'postProcessing'
    if 'vpStations' in meta:
        quantities = [('wake','U',3*meta['vpStations'])]
    else:
        quantities = [(d,f,9) for d in ('hullForces',*meta['loadMonitors'].values())
                      for f in ('force.dat','moment.dat')]
        n = len(meta['wakePositions'])
        quantities.extend([('wake','U',3*n),('wake','k',n),('wake','omega',n),('wall','yPlus.dat',0)])
    for d,f,width in quantities:
        matches = list((post/d).glob('*/'+f))
        need(len(matches)==1,'Missing or ambiguous monitor '+d+'/'+f)
        p = matches[0]
        idx = 0
        patches = set()
        with p.open() as stream:
            for line in stream:
                line = line.partition('#')[0].strip()
                if not line: continue
                row = line.replace('(',' ').replace(')',' ').split()
                need(idx<len(times) and near(float(row[0]),times[idx]), 'Monitor clock gap or overlap in '+str(p))
                values = row[1:] if width else row[2:]
                need(len(values)==(width or 3) and all(abs(float(x))<1e20 for x in values), 'Bad monitor '+str(p))
                if not width:
                    need(row[1] in meta['patches'] and row[1] not in patches,'Invalid wall record')
                    patches.add(row[1])
                    if len(patches)<len(meta['patches']): continue
                    patches.clear()
                idx += 1
        need(idx==len(times) and not patches,'Truncated monitor '+str(p))
        yield p,Path('postProcessing')/d/'0'/f


def stitch(case,state,meta):
    """Raw source logs and monitor files remain intact for review."""
    prev = dict(end=0.,index=0)
    for k,seg in enumerate(state['segments'],1):
        folder = case/HIST/str(k)
        times,actual = clock(folder,prev,seg['end'],meta['timing']['maxDeltaT'])
        need(actual==seg, 'History metadata mismatch')
        for p,rel in [(folder/LOG,Path(LOG)),*monitors(folder,meta,times)]:
            out = case/rel
            out.parent.mkdir(parents=True,exist_ok=True)
            with out.open('xb' if k==1 else 'ab') as dest, p.open('rb') as src:
                shutil.copyfileobj(src,dest)
                dest.write(b'\n')
        prev = seg


def seal(case,archive=None):
    pending = read(case/'pending13.json')
    need(pending['control']==digest([case/'system/controlDict'],case),'Control settings changed during segment')
    meta = metadata(case)
    cfg = meta['timing']
    state = read(case/STATE) if (case/STATE).exists() else dict(segments=[])
    parts = state['segments']
    prev = parts[-1] if parts else dict(end=0.,index=0)
    need(prev['end']==pending['start'],'Mismatched segment')
    times,seg = clock(case,prev,pending['target'],cfg['maxDeltaT'])
    if 'vpStations' in meta:
        need(near(seg['end'],pending['target']) and
             all(near(t,(prev['index']+j)*cfg['maxDeltaT']) for j,t in enumerate(times,1)),
             'Incomplete fixed-step wake segment')
    list(monitors(case,meta,times))
    done = near(seg['end'],cfg['end'])
    if not done:
        restart(case,seg)
    folder = case/HIST/str(len(parts)+1)
    folder.mkdir()
    for name in (LOG,'postProcessing','pending13.json'):
        (case/name).rename(folder/name)
    shutil.copyfile(case/'system/controlDict',folder/'controlDict')
    parts.append(seg)
    state.update(complete=done,wallSeconds=sum(p['wallSeconds'] for p in parts))
    if done:
        state.pop('sha256',None)
        stitch(case,state,meta)
    else:
        paths = payload(case,state)
        state['sha256'] = digest(paths,case)
    atomic(case/STATE,json.dumps(state,indent=2)+'\n')
    if archive and not done:
        with tarfile.open(archive,'x') as tar:
            for p in [case/STATE,*paths]:
                tar.add(p,arcname=str(Path(case.name)/p.relative_to(case)),recursive=False)
    print('SEGMENT13',seg,'complete',done)
    return state


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=('begin','seal','verify'))
    p.add_argument('case',type=Path)
    p.add_argument('--until',type=float,help='Absolute physical endpoint in seconds')
    p.add_argument('--tar',type=Path,help='Write a new .tar only for a valid, unfinished checkpoint')
    args = p.parse_args()
    if args.action=='begin': begin(args.case,args.until)
    elif args.action=='seal': seal(args.case,args.tar)
    else: verify(args.case,read(args.case/STATE))


