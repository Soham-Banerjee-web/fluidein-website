// Serial harmonic pressure influence for one stationary, open background region.
// The fringe has unit potential, the outlet has zero. Other exterior faces
// are insulating. All weights are positive finite-volume transmissibilities.
#ifndef FLUSIM_HARMONIC36
#define FLUSIM_HARMONIC36
#include <vector>
#include <cmath>
#include <stdexcept>
#include <algorithm>
namespace flusim36 {
struct Harmonic
{
    using Vec=std::vector<double>;
    struct Edge { int a,b; double w; };
    std::vector<Edge> edges;
    Vec diag, rhs, x;
    double response=0,relative=0;
    int iterations=0;
    explicit Harmonic(int n):diag(n),rhs(n),x(n){}
    void edge(int a,int b,double w)
    {
        if (!(w>0 && std::isfinite(w)) || a<0 || a>=int(x.size()) || b>=int(x.size()) || a==b || b < -2)
            throw std::runtime_error("invalid pressure edge");
        diag[a]+=w;
        if(b>=0){diag[b]+=w;edges.push_back({a,b,w});}
        if(b==-1)rhs[a]+=w;
    }
    double dot(const Vec& a,const Vec& b) const
    {
        double s=0;
        for(int i=0;i<int(a.size());++i)s+=a[i]*b[i];
        return s;
    }
    void apply(const Vec& a,Vec& y) const
    {
        for(int i=0;i<int(a.size());++i)y[i]=diag[i]*a[i];
        for(const auto& e:edges){y[e.a]-=e.w*a[e.b];y[e.b]-=e.w*a[e.a];}
    }
    void solve()
    {
        const int n=int(diag.size());
        Vec r=rhs,z(n),d(n),y(n),inv(n);
        double total=0,outlet=0;
        for(int i=0;i<n;++i){
            inv[i]=diag[i]>0?1./diag[i]:0;
            total+=rhs[i];outlet+=diag[i]-rhs[i];
            z[i]=d[i]=inv[i]*r[i];
        }
        for(const auto& e:edges)outlet-=2*e.w;
        if(!(total>0 && outlet>1.e-12*total))throw std::runtime_error("missing pressure ports");
        const double scale=dot(rhs,rhs);
        double rz=dot(r,z);
        for(iterations=1;iterations<=3500;++iterations)
        {
            apply(d,y);
            double den=dot(d,y);
            if(!(den>0 && std::isfinite(den)))throw std::runtime_error("singular influence");
            double alpha=rz/den;
            for(int i=0;i<n;++i){x[i]+=alpha*d[i];r[i]-=alpha*y[i];z[i]=inv[i]*r[i];}
            if(dot(r,r)<=1.e-22*scale)break;
            double next=dot(r,z);
            for(int i=0;i<n;++i)d[i]=z[i]+(next/rz)*d[i];
            rz=next;
        }
        apply(x,y);response=0;
        for(int i=0;i<n;++i){
            if(!(x[i]>=-1e-7 && x[i]<=1.0000001))throw std::runtime_error("unbounded pressure influence");
            y[i]-=rhs[i];
            response+=rhs[i]*(1.-x[i]);
        }
        relative=std::sqrt(dot(y,y)/scale);
        if(!(relative<=2.e-11 && response>1.e-12*total))
            throw std::runtime_error("pressure influence did not converge");
    }
};
}
#endif
