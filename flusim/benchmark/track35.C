// Serial per-update audit for native overset motion and flow. No field corrections.
#include "fvCFD.H"
#include "fvMeshFunctionObject.H"
#include "addToRunTimeSelectionTable.H"
#include "cellCellStencilObject.H"
#include "mapDistribute.H"
#include <array>
#include <vector>
#include <fstream>
#include <map>
#include <iomanip>
#include <cmath>

namespace Foam {
namespace functionObjects {
class track35 : public fvMeshFunctionObject {
    const bool flow_;
    const scalar nu_;
    labelList previous;
    scalarField oldP;
    label last_=-1;

public:
    TypeName("track35");
    track35(const word& name, const Time& t, const dictionary& d)
    :fvMeshFunctionObject(name,t,d),flow_(d.get<bool>("measureFlow")),nu_(d.get<scalar>("nu")) {}
    bool write() override {return true;}
    bool execute() override;
};
defineTypeNameAndDebug(track35,0);
addToRunTimeSelectionTable(functionObject,track35,dictionary);

bool track35::execute()
{
    const fvMesh& mesh=mesh_;
    const auto step=mesh.time().timeIndex();
    if (!step || step==last_) return true;
    if (Pstream::parRun()) FatalErrorInFunction<<"Serial audit only"<<exit(FatalError);
    const scalar t=mesh.time().value(),dt=mesh.time().deltaTValue();
    const auto& stencil=Stencil::New(mesh);
    const auto& types=stencil.cellTypes();
    const auto& cells=stencil.cellStencil();
    const auto& weights=stencil.cellInterpolationWeights();
    const auto& cc=mesh.cellCentres();
    const auto& adj=mesh.cellCells();
    const label n=mesh.nCells();
    const label calc=cellCellStencil::CALCULATED, recv=cellCellStencil::INTERPOLATED, hole=cellCellStencil::HOLE;
    labelList zone(n,0), ids(n);
    forAll(mesh.cellZones(),z) for(label c : mesh.cellZones()[z]) zone[c]=z+1;
    forAll(ids,i) ids[i]=i;
    stencil.cellInterpolationMap().distribute(ids);
    std::vector<unsigned char> want(n,0);
    forAll(types,i) if(types[i]==hole && !zone[i])
        for(label j:adj[i]) if(types[j]!=hole)want[j]=1;
    const label patch=mesh.boundaryMesh().findPatchID("fringe");
    if(patch<0) FatalErrorInFunction<<"Missing fringe"<<exit(FatalError);
    for(label i:mesh.boundaryMesh()[patch].faceCells())want[i]=1;
    forAll(types,i) if(want[i]==1)
        for(label j:adj[i]) if(!want[j] && types[j]!=hole)want[j]=2;
    typedef std::array<int,3> Key;
    std::map<Key,std::vector<label>> bins;
    auto key=[](const point& p)
    {
        Key q;
        for(int a=0;a<3;++a) q[a]=int(std::floor(p[a]*100.));
        return q;
    };
    boundBox area(cc[0],cc[0]);
    forAll(types,i) if (want[i])
    {
        area.add(cc[i]);
        bins[key(cc[i])].push_back(i);
    }
    if (bins.empty()) FatalErrorInFunction<<"Empty overlap"<<exit(FatalError);
    labelList match(mesh.nCells(),-1);
    forAll(types,i)
    {
        if (types[i]!=cellCellStencil::CALCULATED) continue;
        auto box=mesh.cellBb(i);
        if (!area.overlaps(box)) continue;
        const auto lo=key(box.min());
        const auto hi=key(box.max());
        for(int a=lo[0];a<=hi[0];++a)
        for(int b=lo[1];b<=hi[1];++b)
        for(int c=lo[2];c<=hi[2];++c)
        {
            const auto iter=bins.find(Key{{a,b,c}});
            if (iter==bins.end()) continue;
            for (const label j: iter->second)
            {
                if (match[j]!=-1 || bool(zone[j])==bool(zone[i])) continue;
                if (box.contains(cc[j]) && mesh.pointInCell(cc[j],i,polyMesh::CELL_TETS))
                    match[j]=i;
            }
        }
    }

    std::ofstream report("live35.csv",std::ios::app),bad("cells35.csv",std::ios::app),motion("positions35.csv",std::ios::app);
    report<<std::setprecision(16);bad<<std::setprecision(16);motion<<std::setprecision(16);
    if(last_<0){
        report<<"step,t,dt,cells,calculated,receivers,holes,changed,firstBG,secondBG,firstCtl,secondCtl,wrong,miss,wall,invalid,indirect,hostAbsent,weightError,linearRms,co,meshCo,throughput,externalNet,interfaceNet,interfaceAbs,gcl,pMin,pMax,uPeak,pJump,switchJump,momDefect,momScale,momAbs,divL1,wallLeak\n";
        bad<<"step,t,reason,cell,region,layer,state,host,x,y,z\n";
        motion<<"step,t,zone,point,x,y,z\n";
    }
    auto issue=[&](label i,const char* reason){
        bad<<step<<','<<t<<','<<reason<<','<<i<<','<<zone[i]<<','<<label(want[i])<<','<<types[i]<<','<<match[i]<<','<<cc[i].x()<<','<<cc[i].y()<<','<<cc[i].z()<<'\n';
    };
    label cnt[4]={0,0,0,0}, rings[4]={0,0,0,0},changed=0,wrong=0,miss=0,wall=0,invalid=0,indirect=0,absent=0;
    scalar weightError=0,sum2=0;
    forAll(types,i){
        const label ty=types[i];
        if(ty==calc)++cnt[0];else if(ty==recv)++cnt[1];else if(ty==hole)++cnt[2];else ++cnt[3];
        if(previous.size() && ty!=previous[i])++changed;
        if((ty==recv)!=(want[i]==1) || (zone[i] && ty==hole) || (want[i]==2 && ty!=calc) || (ty!=calc && ty!=recv && ty!=hole)){
            ++wrong; issue(i,"state");
        }
        if(want[i]){
            ++rings[(zone[i]?2:0)+want[i]-1];
            if(match[i]<0){++miss;issue(i,"missing");}
        }
        if(ty!=recv) continue;
        const auto& row=cells[i];const auto& w=weights[i];
        bool fail=row.size()==0 || row.size()!=w.size(), has=false, secondary=false, active=false;
        scalar total=0; vector reconstructed=vector::zero;
        if(!fail) forAll(row,k){
            if(row[k]<0 || row[k]>=ids.size()){fail=true;continue;}
            label j=ids[row[k]];
            if(j<0 || j>=n || !std::isfinite(w[k]) || w[k]<-1.e-12){fail=true;continue;}
            total+=w[k];reconstructed+=w[k]*cc[j];
            if(w[k]<=0) continue;
            if(types[j]!=calc && types[j]!=recv)fail=true;
            if(bool(zone[i])==bool(zone[j]))fail=true;
            if(types[j]==recv)secondary=true;
            if(j==match[i])has=true;
            if(types[j]==calc)active=true;
        }
        weightError=max(weightError,mag(total-1));
        if(fail || !active || mag(total-1)>1.e-8){++invalid;issue(i,"weight");}
        if(secondary){++indirect;issue(i,"indirect");}
        if(!has){++absent;issue(i,"hostAbsent");}
        sum2+=magSqr(reconstructed-cc[i]);
    }
    forAll(mesh.boundaryMesh(),i) if(i!=patch)
        for(label c:mesh.boundaryMesh()[i].faceCells()) if(types[c]!=calc){++wall;issue(c,"physicalBoundary");}
    std::ifstream samples("probes35");
    label reg,id;
    while(samples>>reg>>id){
        const point& p=mesh.points()[id];
        motion<<step<<','<<t<<','<<reg<<','<<id<<','<<p.x()<<','<<p.y()<<','<<p.z()<<'\n';
    }
    scalar co=0,mco=0,q=0,net=0,inter=0,absInter=0,gcl=0,lo=GREAT,hi=-GREAT,uMax=0,pjump=0,swapJump=0,ms=0,ma=0,divL1=0,wallLeak=0;
    vector md=vector::zero;
    const auto& mp=mesh.phi();
    const auto& owner=mesh.faceOwner();const auto& nei=mesh.faceNeighbour();
    const auto& vol=mesh.V();
    scalarField divM(n,0.),absM(n,0.);
    forAll(nei,i){
        const scalar v=mp[i];divM[owner[i]]+=v;divM[nei[i]]-=v;
        absM[owner[i]]+=mag(v);absM[nei[i]]+=mag(v);
    }
    forAll(mesh.boundaryMesh(),b){
        const auto& fc=mesh.boundaryMesh()[b].faceCells();
        forAll(fc,j){scalar v=mp.boundaryField()[b][j];divM[fc[j]]+=v;absM[fc[j]]+=mag(v);}
    }
    forAll(vol,i){
        gcl=max(gcl,mag(divM[i])*dt/vol[i]);mco=max(mco,.5*absM[i]*dt/vol[i]);
    }
    // A change is recorded only when two consecutive motion states exist.
    std::ofstream transitions("switches35.csv",std::ios::app);
    transitions<<std::setprecision(16);
    if(last_<0)transitions<<"step,t,cell,zone,from,to,x,y,z,validPair,jump\n";
    auto changedCell=[&](label i,bool both,scalar jump) {
        transitions<<step<<','<<t<<','<<i<<','<<zone[i]<<','<<previous[i]<<','<<types[i]<<','
            <<cc[i].x()<<','<<cc[i].y()<<','<<cc[i].z()<<','<<int(both)<<','<<jump<<'\n';
    };
    if(!flow_ && previous.size())forAll(types,i)if(types[i]!=previous[i])changedCell(i,false,0);
    if(flow_){
        const auto& U=mesh.lookupObject<volVectorField>("U");
        const auto& p=mesh.lookupObject<volScalarField>("p");
        const auto& phi=mesh.lookupObject<surfaceScalarField>("phi");
        scalarField div(n,0.),absQ(n,0.);
        // Integrate on each component to expose cancellation across interfaces.
        struct Budget {
            vector ddt=vector::zero, conv=vector::zero, visc=vector::zero, grad=vector::zero, normal=vector::zero;
            scalar net=0,abs=0,inward=0,outward=0,scale=0,nscale=0,l1=0,nl1=0;
        };
        std::vector<Budget> zones(mesh.cellZones().size()+1);
        forAll(nei,i){
            const label a=owner[i],b=nei[i];scalar v=phi[i];
            div[a]+=v;div[b]-=v;absQ[a]+=mag(v);absQ[b]+=mag(v);
            if((types[a]==calc)!=(types[b]==calc)){
                scalar s=(types[a]==calc?1:-1)*v;inter+=s;absInter+=mag(s);
                auto& z=zones[zone[types[a]==calc?a:b]];z.net+=s;z.abs+=mag(s);if(s<0)z.inward-=s;else z.outward+=s;
            }
        }
        forAll(mesh.boundaryMesh(),b){
            const auto& fc=mesh.boundaryMesh()[b].faceCells();
            forAll(fc,j){
                scalar v=phi.boundaryField()[b][j];
                div[fc[j]]+=v;absQ[fc[j]]+=mag(v);
                if(b==patch)continue;
                if(mesh.boundaryMesh()[b].type()=="wall"){wallLeak+=mag(v);continue;}
                net+=v;q+=.5*mag(v);
            }
        }
        // Compare the raw incidence sum with the native surfaceSum operator.
        // Keep holes separate. A large value never disappears from the gate.
        auto ss=fvc::surfaceSum(mag(phi));
        std::ofstream maxima("courant35.csv",std::ios::app);
        maxima<<std::setprecision(16);
        if(last_<0)maxima<<"step,zone,role,method,cell,x,y,z,volume,co,raw,native\n";
        for(label role=0;role<3;++role){
            const label ty=role==0?calc:(role==1?recv:hole);
            for(label op=0;op<2;++op){
                label id=-1;scalar best=-1;
                forAll(vol,i)if(types[i]==ty){
                    const scalar v=.5*dt*(op?ss()[i]:absQ[i])/vol[i];
                    if(v>best){best=v;id=i;}
                }
                if(id<0)FatalErrorInFunction<<"Absent state for Courant audit"<<exit(FatalError);
                maxima<<step<<','<<zone[id]<<','<<role<<','<<op<<','<<id<<','<<cc[id].x()<<','<<cc[id].y()<<','<<cc[id].z()
                    <<','<<vol[id]<<','<<best<<','<<.5*dt*absQ[id]/vol[id]<<','<<.5*dt*ss()[id]/vol[id]<<'\n';
            }
        }
        maxima.close();
        if(!maxima)FatalErrorInFunction<<"Missing Courant table"<<exit(FatalError);
        // Euler momentum budget on currently calculated cells, including local pressure
        // and both parts of the incompressible Newtonian stress. No load inference.
        const dimensionedScalar nu("nu",dimViscosity,nu_);
        auto temp=fvc::ddt(U);
        auto conv=fvc::div(phi,U);
        auto pg=fvc::grad(p);
        // Independent projection check. This does not replace the Gauss budget.
        auto normalGrad=fvc::reconstruct(fvc::snGrad(p)*mesh.magSf());
        auto diff=fvc::laplacian(nu,U);
        auto dev=fvc::div(nu*dev2(T(fvc::grad(U))),"div((nuEff*dev2(T(grad(U)))))");
        forAll(vol,i){
            if(previous.size() && types[i]!=previous[i]){
                const bool ok=types[i]!=hole && previous[i]!=hole;
                changedCell(i,ok,ok?mag(p[i]-oldP[i]):0);
            }
            if(types[i]==hole) continue;
            co=max(co,.5*absQ[i]*dt/vol[i]);
            lo=min(lo,p[i]);hi=max(hi,p[i]);uMax=max(uMax,mag(U[i]));
            if(oldP.size() && previous[i]!=hole){
                const scalar jump=mag(p[i]-oldP[i]);pjump=max(pjump,jump);
                if(types[i]!=previous[i])swapJump=max(swapJump,jump);
            }
            if(types[i]!=calc)continue;
            divL1+=mag(div[i]);
            const vector d=(temp()[i]+conv()[i]+pg()[i]-diff()[i]-dev()[i])*vol[i];
            md+=d; ma+=mag(d);
            auto& z=zones[zone[i]];
            z.ddt+=vol[i]*temp()[i];z.conv+=vol[i]*conv()[i];
            z.visc-=vol[i]*(diff()[i]+dev()[i]);z.grad+=vol[i]*pg()[i];z.normal+=vol[i]*normalGrad()[i];
            const scalar common=vol[i]*(mag(temp()[i])+mag(conv()[i])+mag(diff()[i])+mag(dev()[i]));
            z.scale+=common+vol[i]*mag(pg()[i]);z.nscale+=common+vol[i]*mag(normalGrad()[i]);
            z.l1+=mag(d);z.nl1+=mag(d+vol[i]*(normalGrad()[i]-pg()[i]));
            ms+=vol[i]*(mag(temp()[i])+mag(conv()[i])+mag(pg()[i])+mag(diff()[i])+mag(dev()[i]));
        }
        std::ofstream detail("balance35.csv",std::ios::app);
        detail<<std::setprecision(16);
        if(last_<0){
            detail<<"step,zone,net,abs,in,out,scale,nscale,l1,nl1";
            for(const char* k:{"ddt","conv","visc","grad","normal"})for(char a:{'X','Y','Z'})detail<<','<<k<<a;
            detail<<'\n';
        }
        label idx=0;
        for(const auto& z:zones){
            detail<<step<<','<<idx++<<','<<z.net<<','<<z.abs<<','<<z.inward<<','<<z.outward<<','<<z.scale<<','<<z.nscale<<','<<z.l1<<','<<z.nl1;
            for(const vector& v:{z.ddt,z.conv,z.visc,z.grad,z.normal})detail<<','<<v.x()<<','<<v.y()<<','<<v.z();
            detail<<'\n';
        }
        detail.close();
        if(!detail)FatalErrorInFunction<<"Missing zonal budget"<<exit(FatalError);
        oldP=p.primitiveField();
    }
    transitions.close();
    if(!transitions)FatalErrorInFunction<<"Missing state history"<<exit(FatalError);
    report<<step<<','<<t<<','<<dt<<','<<n<<','<<cnt[0]<<','<<cnt[1]<<','<<cnt[2]<<','<<changed;
    for(label v:rings)report<<','<<v;
    report<<','<<wrong<<','<<miss<<','<<wall<<','<<invalid<<','<<indirect<<','<<absent<<','<<weightError
          <<','<<std::sqrt(sum2/max(cnt[1],label(1)))<<','<<co<<','<<mco<<','<<q<<','<<net<<','<<inter
          <<','<<absInter<<','<<gcl<<','<<(flow_?lo:0.)<<','<<(flow_?hi:0.)<<','<<uMax<<','<<pjump<<','<<swapJump
          <<','<<mag(md)<<','<<ms<<','<<ma<<','<<divL1<<','<<wallLeak<<'\n';
    report.close();bad.close();motion.close();
    if(!report || !bad || !motion)FatalErrorInFunction<<"Missing monitor file"<<exit(FatalError);
    previous=types;last_=step;
    Info<<"LIVE35 "<<step<<" t "<<t<<" receivers "<<cnt[1]<<" lost "<<miss<<" wrong "<<wrong<<" Co "<<co<<" net "<<net<<" transfer "<<inter<<" GCL "<<gcl<<endl;
    return true;
}
}
}
