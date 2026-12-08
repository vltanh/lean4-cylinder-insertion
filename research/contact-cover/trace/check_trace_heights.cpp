#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>
#include <vector>

using Int = std::int64_t;
constexpr Int Q = 1000000;
struct Interval { Int lo, hi; };
constexpr Interval one{Q,Q}, two{2*Q,2*Q};
Int floor_div(Int a, Int b) { return a>=0 ? a/b : -((-a+b-1)/b); }
Int ceil_div(Int a, Int b) { return -floor_div(-a,b); }
Interval operator+(Interval a, Interval b) { return {a.lo+b.lo,a.hi+b.hi}; }
Interval operator-(Interval a, Interval b) { return {a.lo-b.hi,a.hi-b.lo}; }
Interval neg(Interval a) { return {-a.hi,-a.lo}; }
Interval operator*(Interval a, Interval b) {
    auto v=std::minmax({a.lo*b.lo,a.lo*b.hi,a.hi*b.lo,a.hi*b.hi});
    return {floor_div(v.first,Q),ceil_div(v.second,Q)};
}
Interval reciprocal(Interval a) {
    if (a.lo<=0) std::abort();
    return {floor_div(Q*Q,a.hi),ceil_div(Q*Q,a.lo)};
}
Interval half(Interval a) { return {floor_div(a.lo,2),ceil_div(a.hi,2)}; }
Int isqrt(Int n) {
    Int l=0,h=4*Q;
    if (n<0 || h*h<=n) std::abort();
    while (h-l>1) {
        Int m=(l+h)/2;
        if (m*m<=n) l=m; else h=m;
    }
    return l;
}
Interval root(Interval a) { return {isqrt(a.lo*Q),isqrt(a.hi*Q)+1}; }
Interval bin(Int l,Int h,Int n) {return {floor_div(l*Q,n),ceil_div(h*Q,n)};}
struct Arc {std::array<Interval,3> p,d;};
std::vector<Arc> curve(Interval r,Int n) {
    std::vector<Arc> out;
    Interval k2=r*(two-r),k=root(k2);
    for(Int t=0;t<n;++t) {
        // cos theta=(1-v²)/(1+v²), sin theta=2v/(1+v²), v in [t/n,(t+1)/n].
        Interval c{floor_div(Q*(n*n-(t+1)*(t+1)),n*n+(t+1)*(t+1)),
                   ceil_div(Q*(n*n-t*t),n*n+t*t)};
        Interval s{floor_div(Q*(2*t*n),n*n+t*t),
                   ceil_div(Q*(2*(t+1)*n),n*n+(t+1)*(t+1))};
        for (int cx:{-1,1}) for (int sy:{-1,1}) {
            Interval co=cx<0?neg(c):c, si=sy<0?neg(s):s;
            Interval b=root(two*r+r*r+k2*c*c);
            Arc v;
            v.p={one-half(r*r+k2*c*c),half(k*si*b),k*co};
            v.d={k2*co*si,half(k*co*(b-k2*s*s*reciprocal(b))),neg(k*si)};
            out.push_back(v);
        }
    }
    return out;
}
Interval dot(const std::array<Interval,3>& a,const std::array<Interval,3>& b) {
    return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
}
int main(int argc,char** argv) {
    Int normal=argc>1?std::atoi(argv[1]):16;
    Int radius=argc>2?std::atoi(argv[2]):8;
    Int angle=argc>3?std::atoi(argv[3]):64;
    if (normal<1||normal>2048||radius<1||radius>2048||angle<1||angle>2048) return 1;
    int tested=0,unknown=0;
    for(Int k=0;k<radius;++k) {
        Interval r=bin(765*radius+105*k,765*radius+105*(k+1),1000*radius);
        auto arcs=curve(r,angle);
        for(int largest=0;largest<3;++largest) for(Int i=0;i<normal;++i) for(Int j=0;j<normal;++j) {
            std::array<Interval,3> a{};a[largest]=one;
            a[(largest+1)%3]=bin(i,i+1,normal);a[(largest+2)%3]=bin(j,j+1,normal);
            Int gap=(r*root(dot(a,a))).lo, lo=10*Q,hi=-10*Q;
            std::vector<Interval> heights;
            for(const auto &v:arcs) {
                Interval slope=dot(a,v.d);
                if(slope.lo>0||slope.hi<0)continue;
                Interval h=dot(a,v.p);
                lo=std::min(lo,h.lo);hi=std::max(hi,h.hi);heights.push_back(h);
            }
            ++tested;
            if(hi-lo<2*gap)continue;
            bool remains=false;
            for(auto p:heights) if(p.hi>=lo+gap && p.lo<=hi-gap) {remains=true;break;}
            if(remains)++unknown;
        }
    }
    std::cout<<"tested "<<tested<<" unresolved "<<unknown<<"\n";
    return unknown!=0;
}
