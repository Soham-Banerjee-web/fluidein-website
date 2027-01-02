"""Replay the fixed upstream and fringe surface integrals from the solver log."""
import re
import numpy as np
from gate32 import require
from audit35 import LIMITS

def table(log,tag,n,k):
    lines=re.findall(r'(?m)^'+tag+r' (.*)$',log)
    x=np.array([[float(v) for v in row.replace('(',' ').replace(')',' ').split()] for row in lines])
    require(x.shape==(n,k) and np.isfinite(x).all(),'Incomplete or nonfinite '+tag)
    return x

def crosscheck(log,m):
    n=m['steps'];nz=len(m['ranges']); idx=np.arange(1,n+1)
    b=table(log,'FIXED36',n,19)
    require(np.array_equal(b[:,0],idx) and np.array_equal(b[:,1:3],np.floor(b[:,1:3]))
            and np.all(b[:,1:3]==b[0,1:3]) and b[0,1]>=100 and b[0,2]>=10
            and min(b[:,3])>0 and np.allclose(b[:,3],b[0,3],rtol=1e-12,atol=0)
            and np.all(b[:,5:7]>0),'Invalid fixed slab geometry or throughput')
    momentum=np.linalg.norm(b[:,7:].reshape(n,4,3).sum(1),axis=-1)/b[:,6]
    mass=2*abs(b[:,4])/b[:,5]
    c=table(log,'FRINGE36',n*nz*2,7)
    require(np.array_equal(c[:,0],np.repeat(idx,nz*2)) and
            np.array_equal(c[:,1],np.tile(np.arange(nz),n*2)) and
            np.all(c[:,2]>0) and np.array_equal(c[:,2],np.floor(c[:,2])) and
            np.all(c[:,2].reshape(n,2,nz)[:,0]==c[:,2].reshape(n,2,nz)[:,1]) and
            np.all(c[:,6]+1e-13>=abs(c[:,4])),'Malformed fringe ledger')
    err=abs(c[:,3]-c[:,4]-c[:,5])
    require(np.all(err<=1e-12+1e-10*(abs(c[:,3])+c[:,6])),'Pressure flux does not close')
    return dict(fixedVolumeM3=float(b[0,3]),cells=int(b[0,1]),faces=int(b[0,2]),
                peakFixedMomentum=float(max(momentum)),peakFixedMass=float(max(mass)),
                maxFringeIdentityError=float(max(err)),
                peakMatrixFluxM3S={k:float(max(abs(c[j::nz,4]))) for j,k in enumerate(m['ranges'])})

def constraint(log,m):
    n=m['steps']; nz=len(m['ranges'])
    x=table(log,'CONSTRAINT36',2*n,10)
    f=table(log,'FRINGE36',2*n*nz,7)[::nz]
    require(np.array_equal(x[:,0],np.repeat(np.arange(1,n+1),2)) and
            np.array_equal(x[:,1],f[:,5]) and np.all(x[:,3]>0) and np.all(x[:,6:8]>=0) and
            np.all((x[:,8]>0)&(x[:,8]<=3500)) and np.all(np.isin(x[:,9],[0,1])) and
            x[0,9]==1,'Invalid pressure constraint record')
    before=abs(x[:,1])/x[:,3]
    return dict(beforeOverCorrectedFlux=float(max(before)),afterOverCorrectedFlux=float(max(abs(x[:,2])/x[:,3])),
                transferDefect=float(max(abs(x[:,1]-x[:,4])/x[:,3])),
                peakPressureChangePa=float(max(abs(x[:,5]))*m['rho']),peakFaceChangeM3S=float(max(x[:,6])),
                harmonicResidual=float(max(x[:,7])),rebuilds=int(sum(x[:,9])))
