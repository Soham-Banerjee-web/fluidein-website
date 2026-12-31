#!/usr/bin/env python3
"""Reduce SVA's published laser Doppler velocities at the CFD probes.

Provide the original ZIP archive. Uses xlrd 2.x to read Excel 97 data only.
No workbook content is executed or written back to disk.
"""
from pathlib import Path
import argparse
import base64
import cmath
import gzip
import hashlib
import io
import json
import math
import statistics as st
import zipfile

ORIGIN='https://www.sva-potsdam.de/wp-content/uploads/2016/03/'
SOURCE={.2:'75edb483d6d76ae398bc10a6fc2e8cae9dda6a798a2a869b9a07c698a2debe30',
        .1:'fd42020dad89474c135627538fefc0c48aa3ef759cc6d4174d6ffbb380ae9dda'}
CHECKS={.1:{.7:[1.226,.141,-.073],.97:[1.127,.007,-.107],1.:[.991,-.041,-.078]},
        .2:{.7:[1.237,.150,-.075],.97:[1.139,.010,-.093],1.:[1.001,-.038,-.053]}}
RADII=(.40,.45,.50,.55,.60,.65,.70,.75,.80,.85,.90,.95,.97,1.,1.05,1.10)

def open_archive(path):
    import xlrd
    raw=path.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    matches=[x for x,h in SOURCE.items() if digest==h]
    if len(matches)!=1:raise ValueError('Unknown SVA archive. Check source and SHA-256.')
    x=matches[0]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        files=[v for v in z.infolist() if v.filename.lower().endswith('.xls')]
        if len(files)!=1 or files[0].file_size>48*1024**2:raise ValueError('Unexpected contents')
        book=xlrd.open_workbook(file_contents=z.read(files[0]),on_demand=True)
    return x,book

def phasor(values,cycles):
    mean=st.fmean(values)
    step=math.tau*cycles/len(values)
    return 2*abs(sum((x-mean)*cmath.exp(-1j*step*i) for i,x in enumerate(values)))/len(values)

def reduce_book(x,book):
    """Use one complete turn. Skip duplicate 360-degree line or spreadsheet footer."""
    profile=[]
    names=book.sheet_names()
    for rr in RADII:
        matches=[n for n in names if n.strip().endswith(f'rR={rr:.3f}')]
        if len(matches)!=1:raise ValueError(('Ambiguous radial station',x,rr,matches))
        sheet=book.sheet_by_name(matches[0])
        header=[str(h).strip().lower() for h in sheet.row_values(0,0,5)]
        if header[1:]!=['wx','vx/va-1','wt','wr'] or sheet.nrows<1442:
            raise ValueError(('Unrecognised SVA table',x,rr,header,sheet.nrows))
        data=[]
        for i in range(1440):
            values=sheet.row_values(2+i,0,5)
            if not all(type(v) in (float,int) and math.isfinite(v) for v in values):
                raise ValueError(('Non-numeric record',sheet.name,i,values))
            theta,axial,diff,swirl,radial=values
            if abs(theta-.25*i)>1.e-5 or abs(axial-1-diff)>2.e-4:
                raise ValueError(('Unexpected angle or axial component',sheet.name,i,values))
            data.append((axial,swirl,radial))
        mean=[st.fmean(v) for v in zip(*data)]
        check=CHECKS[x].get(rr)
        if check and math.dist(check,mean)>.06:
            raise ValueError(('Published plot gross discrepancy',x,rr,mean,check))
        profile.append(dict(xOverD=x,rOverR=rr,sheet=sheet.name,mean=mean,
                            bpf=[phasor(v,5) for v in zip(*data)],
                            phaseStd=[st.pstdev(v) for v in zip(*data)]))
        print('LDV',x,rr,mean)
    return dict(source=ORIGIN+f'Velocities-_{x:.3f}D.zip',archiveSha256=SOURCE[x],
                report=ORIGIN+'SVA-report-3754.pdf',workshop=ORIGIN+'smp11_case22_pres_VEL.pdf',
                measurement='SVA Potsdam VP1304 Case 2.2 LDV, smp 2011',
                workingPoint=dict(slide=5,VA=7.204,n=23,KT=.250,KQ=.0725,diameter=.25,
                                  rho=997.1,nu=.903e-6),
                componentOrder=['axial','tangential','radial'],units='velocity divided by VA',
                angularBins=1440,method='Mean of columns wx, Wt and Wr over equally spaced angles 0 to 359.75 degrees. BPF is the magnitude of the fifth shaft harmonic. Positive along flow, in rotation direction and radially outward.',
                limitations='Phase-averaged LDV. Phase standard deviation includes coherent variations. It does not estimate experimental uncertainty or turbulent kinetic energy.',
                profile=profile)

def inspect(book):
    print('Sheets',book.sheet_names()[:10])
    for s in range(min(4,book.nsheets)):
        t=book.sheet_by_index(s)
        print(t.name,t.nrows,t.ncols)
        for i in list(range(min(8,t.nrows)))+[t.nrows-1]:
            print(i,t.row_values(i,0,min(8,t.ncols)))

def write_result(result,out):
    body=json.dumps(result,allow_nan=False,separators=(',',':'))
    out.write_text(body+'\n',encoding='utf8')
    packed=base64.b64encode(gzip.compress(body.encode(),mtime=0)).decode()
    for k in range(0,len(packed),1200):print('MEASURED:'+packed[k:k+1200])
    print('LDV_SHA256:'+hashlib.sha256(body.encode()).hexdigest())

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('path',type=Path)
    p.add_argument('--inspect',action='store_true')
    a=p.parse_args()
    x,book=open_archive(a.path)
    try:
        if a.inspect:inspect(book)
        else:write_result(reduce_book(x,book),Path(f'ldv-{round(x*1000):04d}.json'))
    finally:book.release_resources()
