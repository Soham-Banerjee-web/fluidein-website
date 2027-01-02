// Included inside the final non-orthogonal iteration, before pressure relaxation.
{
    const surfaceScalarField pressureFlux36("pressureFlux36", pEqn.flux());
    phi = phiHbyA - pressureFlux36;
    const tmp<volVectorField> gauss36 = fvc::grad(p);
    const tmp<volVectorField> face36 = fvc::reconstruct(pressureFlux36/rAUf);
    const label inlet36 = mesh.boundaryMesh().findPatchID("inlet");
    if (inlet36 < 0) FatalErrorInFunction << "Missing inlet" << exit(FatalError);
    scalar delta36=0, scale36=0, closure36=0;
    forAll(mesh.V(), i)
    {
        if (cellMask[i] < 0.5 || interpolatedCells[i] < 0.5) continue;
        delta36 += mesh.V()[i]*mag(gauss36()[i]-face36()[i]);
        scale36 += mesh.V()[i]*(mag(gauss36()[i])+mag(face36()[i]));
    }
    forAll(phi, i)
        closure36 = max(closure36, mag(phi[i]+pressureFlux36[i]-phiHbyA[i]));
    forAll(phi.boundaryField(), b)
        forAll(phi.boundaryField()[b], j)
            closure36 = max(closure36, mag(phi.boundaryField()[b][j]+pressureFlux36.boundaryField()[b][j]-phiHbyA.boundaryField()[b][j]));
    Info << "PROJECTION36 " << runTime.timeIndex() << " " << runTime.value()
         << " " << gAverage(U.boundaryField()[inlet36]).x()
         << " " << delta36 << " " << scale36 << " " << closure36 << endl;
}
