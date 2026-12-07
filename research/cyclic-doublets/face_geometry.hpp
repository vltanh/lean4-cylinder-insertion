#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
using std::min;
using std::max;
using Wide = __int128_t;
constexpr int unit = 64, half = 180*unit, turn = 2*half;
constexpr int scale = 1000000, clearance = 765300;
struct Interval {int lo, hi;};
Interval point(int n) {return {n,n};}
Interval add(Interval a, Interval b) {return {a.lo+b.lo, a.hi+b.hi};}
Interval neg(Interval a) {return {-a.hi,-a.lo};}
Interval sub(Interval a, Interval b) {return add(a,neg(b));}
bool restrict_to(Interval& a, Interval b) {
    a.lo=max(a.lo,b.lo); a.hi=min(a.hi,b.hi);
    return a.lo<=a.hi;
}

Interval at_cos[turn];
int decreasing_upper[half+1], radius[2*scale+1];
constexpr int64_t fixed=1000000000000000LL;
int64_t divide_up(Wide a, Wide b) {return (a+b-1)/b;}
Interval sine_first_quadrant(int a) {
    if (a==0) return {0,0};
    if (a==half/2) return {scale,scale};
    auto xlo=int64_t(Wide(a)*3141592653589793LL/half);
    auto xhi=divide_up(Wide(a)*3141592653589794LL,half);
    int64_t term_lo=xlo, term_hi=xhi, sum_lo=term_lo, sum_hi=term_hi;
    for (int k=1;k<=8;k++) {
        Wide divisor=Wide(fixed)*(2*k)*(2*k+1);
        term_lo=(Wide(term_lo)*xlo/fixed)*xlo/divisor;
        term_hi=divide_up(Wide(divide_up(Wide(term_hi)*xhi,fixed))*xhi,divisor);
        if (k%2) {sum_lo-=term_hi; sum_hi-=term_lo;}
        else {if(k<8)sum_lo+=term_lo; sum_hi+=term_hi;}
    }
    // Alternating partial sums through terms 7 and 8 enclose sin(x).
    return {int(Wide(max(int64_t(0),sum_lo))*scale/fixed),int(divide_up(Wide(sum_hi)*scale,fixed))};
}
void init_tables() {
    for (int i=0;i<turn;i++) {
        int a=min(i,turn-i);
        Interval v=sine_first_quadrant(std::abs(half/2-a));
        at_cos[i]=a<=half/2?v:neg(v);
    }
    for (int a=0;a<=half;a++) {
        decreasing_upper[a]=a?min(decreasing_upper[a-1],at_cos[a].hi):scale;
    }
    int a=half;
    for (int b=-scale;b<=scale;b++) {
        while (a>0 && decreasing_upper[a]<b) --a;
        radius[b+scale]=min(a+1,half);
    }
}
int mod_turn(int a) {int r=a%turn; return r<0?r+turn:r;}
Interval cos_range(Interval a) {
    if (a.hi-a.lo>=turn) return {-scale,scale};
    auto l=at_cos[mod_turn(a.lo)], h=at_cos[mod_turn(a.hi)];
    Interval v{min(l.lo,h.lo),max(l.hi,h.hi)};
    if(mod_turn(-a.lo)<=a.hi-a.lo) v.hi=scale;
    if(mod_turn(half-a.lo)<=a.hi-a.lo) v.lo=-scale;
    return v;
}
struct Box {Interval interior[4][3], phase[7];};
int edge_slot(int i,int j);
Interval ray(const Box& b,int i,int k) {
    return k==0?point(0):k==1?sub(point(half),b.interior[i][2]):add(point(half),b.interior[i][1]);
}
bool project(Box& b,int i,int k,int foot,int lower,bool positive) {
    if(lower>scale) return false;
    if(lower<=-scale) return true;
    Interval r=ray(b,i,k);
    if(!positive) r=add(r,point(half));
    auto d=sub(b.phase[foot],r);
    int t=radius[lower+scale];
    Interval possible{4*turn,-4*turn};
    // Phases lie in [0,360], signed rays in [0,540] degrees.
    for(int j=-2;j<=2;j++) {
        int lo=max(d.lo,j*turn-t), hi=min(d.hi,j*turn+t);
        if(lo<=hi) {possible.lo=min(possible.lo,lo); possible.hi=max(possible.hi,hi);}
    }
    if(possible.lo>possible.hi || !restrict_to(b.phase[foot],add(r,possible)))return false;
    auto v=sub(b.phase[foot],possible);
    if(!positive)v=sub(v,point(half));
    if(k==1)return restrict_to(b.interior[i][2],sub(point(half),v));
    if(k==2)return restrict_to(b.interior[i][1],sub(v,point(half)));
    return true;
}
constexpr int cycles[][4]={{0,1,2,-1},{0,1,3,-1},{0,2,3,-1},{1,2,3,-1},
                            {0,1,2,3},{0,1,3,2},{0,2,1,3}};
bool compatible_lengths(const Box& b) {
    Interval s[4][4];
    for(int i=0;i<4;i++)for(int j=0;j<4;j++)if(i!=j)
        s[i][j]=cos_range(sub(point(half/2),b.interior[i][edge_slot(i,j)]));
    for(const auto& cycle:cycles) {
        int n=cycle[3]<0?3:4;
        Wide low=1, high=1, rev_low=1, rev_high=1;
        for(int k=0;k<n;k++) {
            int i=cycle[k],j=cycle[(k+1)%n];
            low*=max(0,s[i][j].lo); high*=s[i][j].hi;
            rev_low*=max(0,s[j][i].lo); rev_high*=s[j][i].hi;
        }
        if(low>rev_high || rev_low>high)return false;
    }
    return true;
}
