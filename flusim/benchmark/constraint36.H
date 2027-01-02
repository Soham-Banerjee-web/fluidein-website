// Pressure constraint on the stationary hull component only. A unit head
// response discharges to the outlet without sources in calculated cells.
// Frozen background conductances use Euler dt*|Sf|*delta. Never change the
// closed collar budgets. Report both the native and constrained solution.
{
    const label outlet=mesh.boundaryMesh().findPatchID("outlet");
    if(outlet<0 || Pstream::parRun())FatalErrorInFunction<<"Serial open outlet required"<<exit(FatalError);
    const auto& fc=mesh.boundaryMesh()[outlet].faceCells();
    const auto& area=mesh.magSf();
    const auto& dc=mesh.deltaCoeffs();
    label nbg=0;
    while(nbg<mesh.nCells() && label(z36[nbg])==0)++nbg;
    if(nbg==0 || nbg==mesh.nCells())FatalErrorInFunction<<"No hull partition"<<exit(FatalError);
    for(label i=nbg;i<mesh.nCells();++i)
        if(label(z36[i])==0)FatalErrorInFunction<<"Bad zone order"<<exit(FatalError);
    static std::vector<int> state;
    static flusim36::Harmonic influence(0);
    std::vector<int> role(nbg);
    for(label i=0;i<nbg;++i)role[i]=roles36[i]==cellCellStencil::CALCULATED;
    const bool update=role!=state;
    if(update)
    {
        influence=flusim36::Harmonic(nbg);
        forAll(nei36,i)
        {
            const label a=own36[i],b=nei36[i];
            if(a>=nbg)continue;
            if(b>=nbg)FatalErrorInFunction<<"Unexpected shared face"<<exit(FatalError);
            const scalar w=area[i]*dc[i];
            if(role[a] && role[b])influence.edge(a,b,w);
            else if(role[a]!=role[b])influence.edge(role[a]?a:b,-1,w);
        }
        forAll(fc,i)
        {
            if(fc[i]>=nbg || !role[fc[i]])FatalErrorInFunction<<"Invalid outlet"<<exit(FatalError);
            influence.edge(fc[i],-2,area.boundaryField()[outlet][i]*dc.boundaryField()[outlet][i]);
        }
        influence.solve();
        state=role;
    }
    const scalar dt=runTime.deltaTValue();
    const scalar lambda=pq36[0]/(dt*influence.response);
    auto psi=[&](label c)->scalar{return c<nbg && role[c]?influence.x[c]:1.;};
    auto& pressure=p.primitiveFieldRef();
    forAll(pressure,i)pressure[i]+=lambda*psi(i);
    p.correctBoundaryConditions();
    auto& flux=phi.primitiveFieldRef();
    scalar after=0,absAfter=0,peakDelta=0,outletDelta=0;
    forAll(nei36,i)
    {
        const label a=own36[i],b=nei36[i];
        if(a>=nbg || !(role[a] || role[b]))continue;
        const scalar dq=dt*area[i]*dc[i]*lambda*(psi(a)-psi(b));
        flux[i]+=dq;
        peakDelta=max(peakDelta,mag(dq));
        if(role[a]!=role[b]){after+=(role[a]?1:-1)*flux[i];absAfter+=mag(flux[i]);}
    }
    auto& exitFlux=phi.boundaryFieldRef()[outlet];
    forAll(fc,i)
    {
        const scalar dq=dt*area.boundaryField()[outlet][i]*dc.boundaryField()[outlet][i]*lambda*psi(fc[i]);
        exitFlux[i]+=dq;outletDelta+=dq;
    }
    Info<<"CONSTRAINT36 "<<runTime.timeIndex()<<" "<<pq36[0]<<" "<<after<<" "<<absAfter
        <<" "<<outletDelta<<" "<<lambda<<" "<<peakDelta<<" "<<influence.relative
        <<" "<<influence.iterations<<" "<<int(update)<<endl;
}
