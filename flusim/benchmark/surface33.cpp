// Independent, exact-predicate STL reconstruction check for the foil experiment.
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/boost/graph/helpers.h>
#include <fstream>
#include <iostream>
using K=CGAL::Exact_predicates_inexact_constructions_kernel;
int main(int argc,char **argv){
    if(argc!=2)return 2;
    std::ifstream f(argv[1]);
    CGAL::Surface_mesh<K::Point_3> m;
    std::size_t n,t;
    if(!(f>>n>>t) || !n || !t)return 3;
    for(std::size_t i=0;i<n;++i){
        double x,y,z;
        if(!(f>>x>>y>>z))return 4;
        m.add_vertex({x,y,z});
    }
    for(std::size_t i=0;i<t;++i){
        unsigned a,b,c;
        if(!(f>>a>>b>>c)||a>=n||b>=n||c>=n)return 5;
        using V=decltype(m)::Vertex_index;
        if(m.add_face(V(a),V(b),V(c))==decltype(m)::null_face())return 6;
    }
    if(!m.is_valid()||!CGAL::is_closed(m)||!CGAL::is_triangle_mesh(m))return 7;
    bool crossing=CGAL::Polygon_mesh_processing::does_self_intersect(m);
    std::cout<<"CGAL33 triangles "<<t<<" self-intersection "<<crossing<<'\n';
    return crossing?8:0;
}
