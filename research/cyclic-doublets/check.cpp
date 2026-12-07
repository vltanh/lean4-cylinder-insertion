#include "face_geometry.hpp"
int edge_slot(int i,int j) {return i==3?j:j==3?2:j==(i+1)%3?1:0;}
bool possible(Box& b,int code) {
    constexpr int start[]={0,2,4,6},end[]={2,4,6,7};
    for(int rep=0;rep<5;rep++) {
        for(int i=0;i<4;i++)for(int j=0;j<3;j++)
            if(!restrict_to(b.interior[i][j],sub(point(half),add(b.interior[i][(j+1)%3],b.interior[i][(j+2)%3]))))return false;
        for(int i=0;i<4;i++) {
            Interval* face[3];int n=0;
            for(int j=0;j<4;j++)if(i!=j)face[n++]=&b.interior[j][edge_slot(j,i)];
            for(int j=0;j<3;j++){
                auto u=*face[(j+1)%3], v=*face[(j+2)%3];
                if(!restrict_to(*face[j],{max(u.lo-v.hi,v.lo-u.hi),min(u.hi+v.hi,turn-u.lo-v.lo)}))return false;
            }
        }
        if(!compatible_lengths(b))return false;
        Interval obs[7][4];
        for(int i=0;i<4;i++) for(int p=start[i];p<end[i];p++)
            for(int j=0;j<4;j++)if(i!=j)obs[p][j]=cos_range(sub(b.phase[p],ray(b,i,edge_slot(i,j))));
        auto edge=[&](int i,int j,int p,int q,bool pos){
            int u=pos?obs[q][i].hi:-obs[q][i].lo;
            int v=pos?obs[p][j].hi:-obs[p][j].lo;
            return project(b,i,edge_slot(i,j),p,clearance-u,pos)
                && project(b,j,edge_slot(j,i),q,clearance-v,pos);
        };
        for(int i=0;i<3;i++){
            int j=(i+1)%3;
            for(int p=start[i];p<end[i];p++)for(int q=start[j];q<end[j];q++)
                if(!edge(i,j,p,q,p%2==0))return false;
            for(int p=start[i];p<end[i];p++)if(!edge(i,3,p,6,!(code>>p&1)))return false;
        }
    }
    return true;
}
uint64_t nodes=0;
int max_depth=0;
bool visit(Box b,int code,int depth){
    ++nodes;max_depth=max(max_depth,depth);
    if(!possible(b,code))return true;
    Interval* best=nullptr;int max_score=-1;
    auto consider=[&](Interval& d,int weight){int score=weight*(d.hi-d.lo);if(score>max_score){max_score=score;best=&d;}};
    for(auto& row:b.interior)for(auto& d:row)consider(d,4);
    for(int f=0;f<7;f++)consider(b.phase[f],f==6?4:3);
    if(best->hi-best->lo<=1)return false;
    int hi=best->hi,m=(hi+best->lo)/2;best->hi=m;
    if(!visit(b,code,depth+1))return false;
    best->lo=m;best->hi=hi;
    return visit(b,code,depth+1);
}
int main(int argc,char** argv){
    if(argc!=2 && argc!=3)return 2;
    int code=std::stoi(argv[1]);if(code<0||code>63)return 2;
    init_tables();
    Box b;
    for(auto& row:b.interior)for(auto& d:row)d={0,half};
    // Radius from |cos(phase)| <= 1-d, rounded outward.
    // The allowed interval starts at acos(1-d), bounded from below by a
    // certified grid point. radius[] is an upper bound, hence use a lower
    // bound obtained directly from the lower cosine table instead.
    int a=0;while(a+1<half/2 && at_cos[a+1].lo>scale-clearance)++a;
    for(int p=0;p<6;p++)b.phase[p]=p%2?Interval{half+a,turn-a}:Interval{a,half-a};
    b.phase[6]={0,turn};
    if(code==21 || code==42){
        // All three pairs straddle the singleton. Rotate the cycle to put
        // its isolated boundary ray first. Invert all feet if necessary.
        b.phase[6]={a,half-a};
        int spread=half-2*a;
        b.interior[3][0]={half-spread,half};
        b.interior[3][1]=b.interior[3][2]={0,spread};
    }
    if(argc==3){
        int s=std::stoi(argv[2]);if(s<0||s>=16)return 2;
        if(!restrict_to(b.phase[6],{turn*s/16,turn*(s+1)/16}))return 0;
    }
    bool ok=visit(b,code,0);
    std::printf("code %d: %s, %llu boxes, depth %d\n",code,ok?"excluded":"unresolved",
                static_cast<unsigned long long>(nodes),max_depth);
    return ok?0:1;
}
