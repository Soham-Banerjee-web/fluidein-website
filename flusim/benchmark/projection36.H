// Included inside the final non-orthogonal iteration, before pressure relaxation.
{
    const surfaceScalarField pressureFlux36("pressureFlux36", pEqn.flux());
    phi = phiHbyA - pressureFlux36;
    const tmp<volVectorField> gauss36 = fvc::grad(p);
    const tmp<volVectorField> face36 = fvc::reconstruct(pressureFlux36/rAUf);
    const label inlet36 = mesh.boundaryMesh().findPatchID("inlet");
    if (inlet36 < 0) FatalErrorInFunction << "Missing inlet" << exit(FatalError);
    scalar delta36=0, scale36=0, closure36=0;
    const auto& roles36 = Stencil::New(mesh).cellTypes();
    forAll(mesh.V(), i)
    {
        if (roles36[i]!=cellCellStencil::CALCULATED) continue;
        delta36 += mesh.V()[i]*mag(gauss36()[i]-face36()[i]);
        scale36 += mesh.V()[i]*(mag(gauss36()[i])+mag(face36()[i]));
    }
    forAll(phi, i)
        closure36 = max(closure36, mag(phi[i]+pressureFlux36[i]-phiHbyA[i]));
    forAll(phi.boundaryField(), b)
        forAll(phi.boundaryField()[b], j)
            closure36 = max(closure36, mag(phi.boundaryField()[b][j]+pressureFlux36.boundaryField()[b][j]-phiHbyA.boundaryField()[b][j]));
    // Integrate the actual matrix flux at each independent fringe, oriented
    // out of the calculated cells. No snGrad approximation and no zone cancellation.
    labelList z36(mesh.nCells(),0);
    forAll(mesh.cellZones(),j) for(label c:mesh.cellZones()[j]) z36[c]=j+1;
    const auto& own36=mesh.faceOwner();
    const auto& nei36=mesh.faceNeighbour();
    const label nz36=1+mesh.cellZones().size();
    scalarField ph36(nz36,0.),pc36(nz36,0.),pq36(nz36,0.),pa36(nz36,0.);
    labelList count36(nz36,0);
    forAll(nei36,i)
    {
        const label a=own36[i], b=nei36[i];
        const bool ac=roles36[a]==cellCellStencil::CALCULATED;
        const bool bc=roles36[b]==cellCellStencil::CALCULATED;
        if (ac==bc) continue;
        const label j=label(z36[ac?a:b]);
        if(j<0 || j>=nz36) FatalErrorInFunction<<"Bad fringe zone"<<exit(FatalError);
        const scalar sign=ac?1:-1;
        ph36[j]+=sign*phiHbyA[i];
        pc36[j]+=sign*pressureFlux36[i];
        pq36[j]+=sign*phi[i];
        pa36[j]+=mag(pressureFlux36[i]);
        ++count36[j];
    }
    forAll(ph36,j)
        Info<<"FRINGE36 "<<runTime.timeIndex()<<" "<<j<<" "<<count36[j]<<" "<<ph36[j]
            <<" "<<pc36[j]<<" "<<pq36[j]<<" "<<pa36[j]<<endl;
    Info << "PROJECTION36 " << runTime.timeIndex() << " " << runTime.value()
         << " " << gAverage(U.boundaryField()[inlet36]).x()
         << " " << delta36 << " " << scale36 << " " << closure36 << endl;
    if (pimple.dict().getOrDefault<bool>("hullConstraint36",false))
    {
        #include "constraint36.H"
    }
}
