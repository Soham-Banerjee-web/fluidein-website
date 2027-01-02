// Serial geometry-only stencil probe. No transport equations or time advancement.
#include "fvCFD.H"
#include "cellCellStencilObject.H"
#include "mapDistribute.H"
#include <fstream>
#include <cmath>
#include <iomanip>
#include "coverage34.H"
using namespace Foam;
int main(int argc, char *argv[])
{
    argList::noParallel();
    argList::addBoolOption("coverage34", "Check opposing calculated cells at both rings");
    argList::addBoolOption("tracePair", "Select diagnostic write index for static classification");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    if (args.found("tracePair")) { ++runTime; }
    const cellCellStencilObject& stencil = Stencil::New(mesh);
    const auto& types=stencil.cellTypes();
    const auto& cells=stencil.cellStencil();
    const auto& weights=stencil.cellInterpolationWeights();
    labelList ids(mesh.nCells());
    forAll(ids,i) ids[i]=i;
    stencil.cellInterpolationMap().distribute(ids);
    if (types.size()!=mesh.nCells() || cells.size()!=mesh.nCells() ||
        weights.size()!=mesh.nCells()) return 2;
    std::ofstream mask("native33.mask",std::ios::binary), donors("native33.donors");
    donors << std::setprecision(17);
    label nr=0;
    forAll(types,i)
    {
        const bool r=types[i]==cellCellStencil::INTERPOLATED;
        mask.put(r?1:types[i]==cellCellStencil::CALCULATED?0:types[i]==cellCellStencil::HOLE?2:3);
        if(!r)continue;
        ++nr;
        const auto& row=cells[i];const auto& w=weights[i];
        if(row.size()!=w.size())return 3;
        donors << i;
        forAll(row,j)
        {
            if(row[j]<0 || row[j]>=ids.size())return 4;
            donors<<" "<<ids[row[j]]<<" "<<w[j];
        }
        donors<<"\n";
    }
    mask.close();donors.close();
    if(!mask || !donors || nr==0)return 5;
    if (args.found("coverage34") && !exportOverlap34(mesh,types)) return 6;
    Info<<"STENCIL33 wrote "<<nr<<" native receiver rows"<<endl;
    return 0;
}
