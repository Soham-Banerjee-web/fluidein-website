// Native cell-centre coverage, independent of how a particular interpolator
// marks wall faces. Serial probe only. No mesh or field modifications.
#include <map>
#include <array>
#include <vector>

namespace Foam {
template<class TypeList>
static bool exportOverlap34(const fvMesh& mesh, const TypeList& types)
{
    const volScalarField zone
    (
        IOobject("zoneID",mesh.time().timeName(),mesh,IOobject::MUST_READ,
                 IOobject::NO_WRITE,false),
        mesh
    );
    const auto& cc=mesh.cellCentres();
    const auto& adj=mesh.cellCells();
    std::vector<unsigned char> want(mesh.nCells(),0);
    // Include both sides of every interface even if a patch has a missing
    // receiver. Include the complete background perimeter and its next ring.
    forAll(types,i)
    {
        if (types[i]==cellCellStencil::INTERPOLATED) want[i]=1;
        if (types[i]!=cellCellStencil::HOLE || zone[i]!=0) continue;
        for (const label j: adj[i])
            if (types[j]!=cellCellStencil::HOLE) want[j]=1;
    }
    label id=mesh.boundaryMesh().findPatchID("fringe");
    if (id<0) return false;
    for (const label c: mesh.boundaryMesh()[id].faceCells()) want[c]=1;
    forAll(types,i)
    {
        if (want[i]!=1) continue;
        for (const label j: adj[i]) if (!want[j]) want[j]=2;
    }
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
    if (bins.empty()) return false;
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
                if (match[j]!=-1 || zone[j]==zone[i]) continue;
                if (box.contains(cc[j]) && mesh.pointInCell(cc[j],i,polyMesh::CELL_TETS))
                    match[j]=i;
            }
        }
    }
    std::ofstream os("native33.coverage");
    forAll(types,i) if (want[i]) os<<i<<" "<<match[i]<<"\n";
    os.close();
    return bool(os);
}
}
