// Independent surface integration over a stationary, all-background fluid slab.
// It is an additional check, never a replacement for moving-grid momentum.
{
    const auto& roles36=Stencil::New(mesh).cellTypes();
    labelList zone36(mesh.nCells(),0);
    forAll(mesh.cellZones(),j) for(label c:mesh.cellZones()[j]) zone36[c]=j+1;
    const auto& V36=mesh.V();
    const auto& owner36=mesh.faceOwner();
    const auto& nei36=mesh.faceNeighbour();
    const auto& centre36=mesh.cellCentres();
    const auto& old36=U.oldTime();
    scalar xmax36=-GREAT;
    forAll(centre36,i) if (zone36[i]<0.5) xmax36=max(xmax36,centre36[i].x());
    // Fixed plane separates the inlet region from the nearest overset patch.
    const scalar cut36=xmax36-0.125;
    boolList inside36(centre36.size(),false);
    scalar vol36=0, mass36=0, abs36=0, speed36=0, scale36=0;
    label n36=0, nf36=0;
    vector storage36=vector::zero, advection36=vector::zero;
    vector pressure36=vector::zero, viscous36=vector::zero;
    forAll(centre36,i) if (zone36[i]<0.5 && centre36[i].x()>cut36)
    {
        if (roles36[i]!=cellCellStencil::CALCULATED)
            FatalErrorInFunction<<"Fixed volume crossed a fringe"<<exit(FatalError);
        inside36[i]=true;
        ++n36;
        vol36+=V36[i];
        const vector du=V36[i]*(U[i]-old36[i])/runTime.deltaTValue();
        storage36+=du;
        scale36+=mag(du);
    }
    const surfaceScalarField pf36("pf36",fvc::interpolate(p));
    const surfaceVectorField du36("du36",fvc::snGrad(U));
    const surfaceTensorField dev36("dev36",fvc::interpolate(dev2(T(fvc::grad(U)))));
    const scalar nu36=laminarTransport.nu()()[0];
    auto face36=[&](const scalar sign, const scalar q, const vector& vel, const vector& sf,
                    const scalar pressure, const vector& gradient, const tensor& dev, scalar meshq)
    {
        ++nf36; mass36+=sign*q; abs36+=mag(q); speed36=max(speed36,mag(meshq));
        const vector adv=sign*q*vel, pf=sign*pressure*sf;
        const vector shear=-sign*nu36*(mag(sf)*gradient+(sf & dev));
        advection36+=adv; pressure36+=pf; viscous36+=shear;
        scale36+=mag(adv)+mag(pf)+mag(shear);
    };
    forAll(nei36,i)
    {
        const label a=owner36[i], b=nei36[i];
        if (inside36[a]==inside36[b]) continue;
        face36(inside36[a]?1:-1,phi[i],U[phi[i]>=0?a:b],mesh.Sf()[i],pf36[i],du36[i],dev36[i],mesh.phi()[i]);
    }
    forAll(mesh.boundaryMesh(),b)
    {
        const auto& fc=mesh.boundaryMesh()[b].faceCells();
        forAll(fc,i) if (inside36[fc[i]])
            face36(1,phi.boundaryField()[b][i],U.boundaryField()[b][i],mesh.Sf().boundaryField()[b][i],
                   pf36.boundaryField()[b][i],du36.boundaryField()[b][i],dev36.boundaryField()[b][i],
                   mesh.phi().boundaryField()[b][i]);
    }
    if (n36<100 || nf36<10 || vol36<=0 || speed36>1.e-13 || abs36<=0 || scale36<=0)
        FatalErrorInFunction<<"Bad stationary control volume"<<exit(FatalError);
    Info<<"FIXED36 "<<runTime.timeIndex()<<" "<<n36<<" "<<nf36<<" "<<vol36<<" "<<mass36<<" "
        <<abs36<<" "<<scale36<<" "<<storage36<<" "<<advection36<<" "<<pressure36<<" "<<viscous36<<endl;
}
