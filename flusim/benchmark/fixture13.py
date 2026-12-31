"""Derive a modified elevator solely from the public v1.3 benchmark geometry."""
from pathlib import Path
import json,hashlib,zipfile,sys
import sweep_geometry as sg
sha=lambda data:hashlib.sha256(data).hexdigest()

def change(source,out,factor):
    if factor not in (.45,.85):raise ValueError('Use one of the two benchmark thickness ratios')
    assert sha(source.read_bytes())=='43516a664a2af4e7594b54be69b26536ca0200571d5d5240a98a07c7abb4e3fb'
    with zipfile.ZipFile(source) as z: d={k:z.read(k) for k in z.namelist()}
    s=json.loads(d['sweep.json'])
    p=next(k for k in s['parts'] if k['name']=='elevator')
    z0=p['pivot'][2]
    name='parts/elevator.stl'
    b,_,_=sg.rewrite(d[name],lambda x:(x[0],x[1],z0+factor*(x[2]-z0)))
    d[name]=b
    p['stlSha256']=sha(b)
    j=json.loads(d['job.json'])
    j['jobId']=sha(b)[:16]
    d['job.json']=json.dumps(j).encode()
    d['sweep.json']=json.dumps(s).encode()
    with zipfile.ZipFile(out,'x') as z:
        for key,data in d.items():
            item=zipfile.ZipInfo(key)
            item.create_system=3
            z.writestr(item,data)
    print('Revised elevator',p['stlSha256'],'archive',sha(out.read_bytes()))

if __name__=='__main__':change(Path(sys.argv[1]),Path(sys.argv[2]),float(sys.argv[3]))
