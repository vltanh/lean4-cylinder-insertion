#pragma once
#include "trig_bounds.hpp"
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
