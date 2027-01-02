#include "harmonic36.H"
#include <cassert>
#include <iostream>
int main()
{
    using flusim36::Harmonic;
    // Two parallel paths. Equivalent conductance 1/3 + 1/2.
    Harmonic h(3);
    h.edge(0,-1,1);h.edge(0,1,1);h.edge(1,-2,1);
    h.edge(2,-1,1);h.edge(2,-2,1);
    h.solve();
    assert(std::abs(h.response-5./6.)<1.e-12);
    assert(std::abs(h.x[0]-2./3.)<1.e-12 && std::abs(h.x[1]-1./3.)<1.e-12);
    for(double q:{-1.,0.,2.}){
        double head=q/h.response;
        assert(std::abs(q-head*(2-h.x[0]-h.x[2]))<1.e-12);
        assert(std::abs(q-head*(h.x[1]+h.x[2]))<1.e-12);
    }
    for(int j=0;j<3;++j){
        bool threw=false;
        try{Harmonic b(1);b.edge(0,-1,j?1:-1);if(j==2)b.edge(1,-2,1);b.solve();}
        catch(const std::runtime_error&){threw=true;}
        assert(threw);
    }
    std::cout<<"Harmonic influence, flux signs, open boundaries and invalid graph checks passed\n";
}
