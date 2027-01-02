"""Steady SST periodic channel validation against independently sourced DNS."""
import json,math,re,sys,os
from pathlib import Path
import numpy as np
from foamcase import write
from wall25 import reference
def prepare(case,ref,yplus,mode,period=1.):
    d,nu,ut,bulk=reference(ref);Re=ut/nu;first=2*yplus/Re
    n=max(2,int(.77/first));n=min(n,32)
    if n*first>=1:n=max(2,int(.95/first))
    if os.environ.get("MESH26_CHANNEL_REFINE")=="1":n=min(n+2,max(2,int(.95/first)))
    if os.environ.get("MESH27_CHANNEL_REFINE")=="1":n=min(n+4,max(2,int(.98/first)))
    lo,hi=1.,4.
    for _ in range(50):
        g=(lo+hi)/2
        if first*sum(g**i for i in range(n))<1:lo=g
        else:hi=g
    G=lo**(n-1)
    vs=[(x,y,z) for y in (0,1,2) for z in (0,period) for x in (0,period)]
    v=' '.join('(%g %g %g)'%a for a in vs)
    block='hex (0 1 3 2 4 5 7 6) (4 4 '+str(n)+') simpleGrading (1 1 '+str(G)+')\nhex (4 5 7 6 8 9 11 10) (4 4 '+str(n)+') simpleGrading (1 1 '+str(1/G)+')'
    # Block axes are x, z, y; order above reverses handedness. Reorder x/y/z.
    block='hex (0 1 5 4 2 3 7 6) (4 '+str(n)+' 4) simpleGrading (1 '+str(G)+' 1)\nhex (4 5 9 8 6 7 11 10) (4 '+str(n)+' 4) simpleGrading (1 '+str(1/G)+' 1)'
    boundary='''walls {type wall; faces ((0 1 3 2) (8 10 11 9));}
    x0 {type cyclic; neighbourPatch x1; faces ((0 2 6 4) (4 6 10 8));}
    x1 {type cyclic; neighbourPatch x0; faces ((1 5 7 3) (5 9 11 7));}
    z0 {type cyclic; neighbourPatch z1; faces ((0 4 5 1) (4 8 9 5));}
    z1 {type cyclic; neighbourPatch z0; faces ((2 3 7 6) (6 7 11 10));}'''
    w=lambda name,b,cls='dictionary':write(case/name,b,cls)
    w('system/blockMeshDict',f'convertToMeters 1; vertices ({v}); blocks ({block}); edges (); boundary ({boundary}); mergePatchPairs ();')
    w('system/controlDict','application simpleFoam; startFrom startTime; startTime 0; stopAt endTime; endTime 1500; deltaT 1; writeControl timeStep; writeInterval 1500; writeFormat ascii; writePrecision 17; writeCompression off; runTimeModifiable false;')
    w('system/fvSchemes','ddtSchemes {default steadyState;} gradSchemes {default Gauss linear;} divSchemes {default none; div(phi,U) bounded Gauss linearUpwind grad(U); div(phi,k) bounded Gauss upwind; div(phi,omega) bounded Gauss upwind; div((nuEff*dev2(T(grad(U))))) Gauss linear;} laplacianSchemes {default Gauss linear corrected;} interpolationSchemes {default linear;} snGradSchemes {default corrected;} wallDist {method meshWave;}')
    w('system/fvSolution','solvers { p {solver GAMG; tolerance 1e-10; relTol .01; smoother GaussSeidel;} "(U|k|omega)" {solver smoothSolver; smoother symGaussSeidel; tolerance 1e-10; relTol .01;} } SIMPLE {nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0;} relaxationFactors {fields {p .3;} equations {U .7; k .5; omega .5;}}')
    w('constant/transportProperties',f'transportModel Newtonian; nu [0 2 -1 0 0 0 0] {nu};')
    w('constant/turbulenceProperties','simulationType RAS; RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }')
    w('constant/fvOptions',f'drive {{type meanVelocityForce; active yes; selectionMode all; fields (U); Ubar ({bulk} 0 0);}}')
    cyclic=' '.join(x+' {type cyclic;}' for x in ('x0','x1','z0','z1'))
    def fld(name,dim,val,bc,cls='volScalarField'):w('0/'+name,f'dimensions {dim}; internalField uniform {val}; boundaryField {{walls {{{bc}}} {cyclic}}}',cls)
    fld('U','[0 1 -1 0 0 0 0]',f'({bulk} 0 0)','type noSlip;','volVectorField')
    fld('p','[0 2 -2 0 0 0 0]',0,'type zeroGradient;')
    fld('k','[0 2 -2 0 0 0 0]',ut**2/.3,'type kqRWallFunction; value uniform .001;')
    fld('omega','[0 0 -1 0 0 0 0]',ut/(.41*first/2),'type omegaWallFunction; value uniform 1;')
    fld('nut','[0 2 -1 0 0 0 0]',nu,('type nutUSpaldingWallFunction;' if mode=='spalding' else 'type nutkWallFunction;')+' value uniform 0;')
    (case/'channel25.json').write_text(json.dumps(dict(reference=str(ref.resolve()),nu=nu,uTauDNS=ut,bulkDNS=bulk,firstHeight=first,targetYPlus=yplus,mode=mode,period=period,halfCells=n,expectedCells=32*n,productionEnabled=False),indent=2))
def report(case):
    p=case/'channel25.json';q=json.loads(p.read_text());d,nu,ut,bulk=reference(Path(q['reference']))
    log=(case/'log.simpleFoam').read_text()
    grads=[float(x) for x in re.findall(r'pressure gradient\s*=\s*([-+0-9.eE]+)',log,re.I)]
    if q.get('finalCorrectorHistory'):
        # meanVelocityForce reports the predictor and final correction separately.
        blocks=re.split(r'(?m)^Time = [^\n]+$',log)[1:]
        assert len(blocks)==q['iterations'],'Missing channel iteration'
        grads=[float(re.findall(r'pressure gradient\s*=\s*([-+0-9.eE]+)',b,re.I)[-1]) for b in blocks]
    assert len(grads)>100 and 'End' in log and all(math.isfinite(x) for x in grads[-100:]),'Incomplete pressure-gradient history'
    g=np.mean(grads[-50:]);assert g>0
    drift=float(np.ptp(grads[-100:])/g);us=math.sqrt(g)
    def vector(f):
        txt=f.read_text();m=re.search(r'internalField\s+nonuniform\s+List<vector>\s+(\d+)\s*\((.*?)\)\s*;',txt,re.S)
        assert m,'Missing vector field';a=np.array([list(map(float,x.split())) for x in re.findall(r'\(([^()]*)\)',m[2])]);assert len(a)==int(m[1]);return a
    latest=case/str(q.get('iterations',1500));C=vector(latest/'C');U=vector(latest/'U')
    assert len(U)==len(C)==q['expectedCells']
    y=np.minimum(C[:,1],2-C[:,1]);truth=np.interp(y,d[:,0],d[:,2])*ut
    err=float(np.sqrt(np.mean(((U[:,0]-truth)/bulk)**2)));shear=abs(us**2/ut**2-1)
    passed=bool(drift<=.005 and err<=.05 and shear<=.05)
    q.update(solvedUTau=us,frictionError=shear,velocityProfileNRMSE=err,pressureGradientDrift=drift,realizedYPlus=us*q['firstHeight']/2/nu,passed=passed)
    p.write_text(json.dumps(q,indent=2));assert passed,'Channel CFD outside acceptance limits'
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare(Path(sys.argv[2]),Path(sys.argv[3]),float(sys.argv[4]),sys.argv[5])
    else:report(Path(sys.argv[2]))
