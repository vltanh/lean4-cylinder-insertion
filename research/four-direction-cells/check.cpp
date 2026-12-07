#include "../cyclic-doublets/face_geometry.hpp"
#include <string>
#include <vector>
#include <iostream>
struct Block { int outer,bit; };
Block block[4][4];
int ty[4],first[5], slots[4][4], neighbor[4][3],width[4];
int edge_slot(int i,int j){return slots[i][j];}
int budget=125000; uint64_t nodes=0;int maxdepth=0;
bool width_bound(Interval& p,Interval& q,int minimum){
    Interval d=sub(p,q),allowed{4*turn,-4*turn};
    for(int k=-3;k<=3;k++){
        int lo=max(d.lo,k*turn+minimum),hi=min(d.hi,k*turn+turn-minimum);
        if(lo<=hi){allowed.lo=min(allowed.lo,lo);allowed.hi=max(allowed.hi,hi);}
    }
    if(allowed.lo>allowed.hi)return false;
    return restrict_to(p,add(q,allowed)) && restrict_to(q,sub(p,allowed));
}
Interval times(Interval a,Interval b){
    int64_t corners[]={int64_t(a.lo)*b.lo,int64_t(a.lo)*b.hi,int64_t(a.hi)*b.lo,int64_t(a.hi)*b.hi};
    int64_t lo=*std::min_element(corners,corners+4), hi=*std::max_element(corners,corners+4);
    return {int(lo/scale)-(lo%scale<0), int(hi/scale)+(hi%scale>0)};
}
Interval average(Interval a){return {a.lo/2-(a.lo%2<0),a.hi/2+(a.hi%2>0)};}
int minabs(Interval a){return max({0,a.lo,-a.hi});}
struct Endpoints{Interval mean,semidifference;};
Endpoints endpoint_range(const Box& b,int i,int j,const Interval obs[7][4]){
    int f=first[i],k=edge_slot(i,j);auto a=b.phase[f];
    if(ty[i]==3)return {obs[f][j],point(0)};
    auto z=b.phase[f+1],center=average(add(a,z)),gap=average(sub(a,z));
    auto phase=sub(center,ray(b,i,k));
    auto c=times(cos_range(phase),cos_range(gap));
    auto v=neg(times(cos_range(sub(point(half/2),phase)),cos_range(sub(point(half/2),gap))));
    restrict_to(c,average(add(obs[f][j],obs[f+1][j])));
    restrict_to(v,average(sub(obs[f][j],obs[f+1][j])));
    int h=at_cos[width[i]/2].hi;restrict_to(c,{-h,h});
    return {c,v};
}
bool possible(Box& b){
    for(int repeat=0;repeat<5;repeat++){
        for(int i=0;i<4;i++){
            if(ty[i]!=3 && !width_bound(b.phase[first[i]],b.phase[first[i]+1],width[i]))return false;
            for(int j=0;j<3;j++)if(!restrict_to(b.interior[i][j],
                sub(point(half),add(b.interior[i][(j+1)%3],b.interior[i][(j+2)%3]))))return false;
        }
        for(int i=0;i<4;i++){
            Interval* face[3];int n=0;
            for(int j=0;j<4;j++)if(i!=j)face[n++]=&b.interior[j][edge_slot(j,i)];
            for(int j=0;j<3;j++){
                auto u=*face[(j+1)%3],v=*face[(j+2)%3];
                if(!restrict_to(*face[j],{max(u.lo-v.hi,v.lo-u.hi),min(u.hi+v.hi,turn-u.lo-v.lo)}))return false;
            }
        }
        if(!compatible_lengths(b))return false;
        Interval obs[7][4];
        for(int i=0;i<4;i++)for(int p=first[i];p<first[i+1];p++)
            for(int j=0;j<4;j++)if(i!=j)obs[p][j]=cos_range(sub(b.phase[p],ray(b,i,edge_slot(i,j))));
        for(int i=0;i<4;i++)for(int j=i+1;j<4;j++) {
            const auto [outer,bit]=block[i][j];
            auto A=endpoint_range(b,i,j,obs),B=endpoint_range(b,j,i,obs);
            if(A.mean.lo>A.mean.hi || B.mean.lo>B.mean.hi || A.semidifference.lo>A.semidifference.hi
               || B.semidifference.lo>B.semidifference.hi)return false;
            auto center=add(A.mean,B.mean);
            int spreadA=minabs(A.semidifference),spreadB=minabs(B.semidifference);
            if(outer<0){
                if((bit?-center.lo:center.hi)<clearance+spreadA+spreadB)return false;
            }else{
                auto diff=outer==i?A.semidifference:B.semidifference;
                int inner=outer==i?spreadB:spreadA;
                if((bit?-diff.lo:diff.hi)<clearance+inner+minabs(center))return false;
            }
            for(int p=first[i];p<first[i+1];p++)for(int q=first[j];q<first[j+1];q++){
                bool pos=!(bit^((outer==i)?p-first[i]:(outer==j)?q-first[j]:0));
                int u=pos?obs[q][i].hi:-obs[q][i].lo;
                int v=pos?obs[p][j].hi:-obs[p][j].lo;
                if(outer!=j)u=min(u,(pos?B.mean.hi:-B.mean.lo)-spreadB);
                if(outer!=i)v=min(v,(pos?A.mean.hi:-A.mean.lo)-spreadA);
                // The signed distances to both opposite endpoints have the same sign in these cases.
                if(!project(b,i,edge_slot(i,j),p,clearance-u,pos) ||
                   !project(b,j,edge_slot(j,i),q,clearance-v,pos))return false;
            }
        }
    }
    return true;
}
bool visit(Box b,int depth){
    ++nodes;maxdepth=max(maxdepth,depth);
    if(nodes>=uint64_t(budget))return false;
    if(!possible(b))return true;
    Interval* best=nullptr;int maxscore=-1;
    auto use=[&](Interval &d,int weight){int k=weight*(d.hi-d.lo);if(k>maxscore){maxscore=k;best=&d;}};
    for(auto& f:b.interior)for(auto& d:f)use(d,4);
    for(int p=0;p<first[4];p++)use(b.phase[p],3);
    if(best->hi-best->lo<=1)return false;
    int h=best->hi,m=(h+best->lo)/2;
    best->hi=m;if(!visit(b,depth+1))return false;
    best->hi=h;best->lo=m;return visit(b,depth+1);
}
int main(int argc,char **argv){
    if(argc!=3)return 2;
    std::string w=argv[1];budget=std::stoi(argv[2]);if(w.size()!=11||w[4]!='-')return 2;
    init_tables();
    int maxwidth[]={45*unit,99*unit,152*unit,0};
    for(int i=0;i<4;i++){
        int t=w[i]-'0'; if(t<0||t>3)return 2;ty[i]=t;width[i]=maxwidth[t];first[i+1]=first[i]+1+(t!=3);
    }
    if(first[4]>7)return 2;
    int ix=5;
    for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
        int v=w[ix++]-'0';if(v<0||v>5)return 2;
        block[i][j]=block[j][i]={v<2?-1:v<4?i:j,v%2};
        if(block[i][j].outer>=0 && ty[block[i][j].outer]==3)return 2;
    }
    Box initial{};for(auto& f:initial.interior)for(auto& d:f)d={0,half};
    std::vector<Box> roots{initial};
    int a=0;while(a+1<half/2 && at_cos[a+1].lo>scale-clearance)++a;
    for(int i=0;i<4;i++){
        std::vector<std::pair<int,int>> options;
        for(int j=0;j<4;j++)if(i!=j){
            int outer=block[i][j].outer;
            int merit=outer==j?1000:outer==i?500:width[j]/unit;
            options.push_back({-merit,j});
        }
        std::sort(options.begin(),options.end());
        // Place an outgoing ray second when the first one is incoming.
        int j=options[0].second;
        if(block[i][j].outer==j && block[i][options[2].second].outer==i)
             std::swap(options[1],options[2]);
        for(int k=0;k<3;k++){neighbor[i][k]=options[k].second;slots[i][neighbor[i][k]]=k;}
        if(block[i][j].outer==j){
            int j2=options[1].second;
            std::vector<Box> next;
            for(auto root:roots)for(int b=0;b<2;b++){
                if(block[i][j2].outer==i && b!=block[i][j2].bit)continue;
                for(int k=0;k<first[i+1]-first[i];k++)
                    root.phase[first[i]+k]=(b^k)?Interval{half+a,turn-a}:Interval{a,half-a};
                next.push_back(root);
            }
            roots.swap(next);
        }else{
            int outer=block[i][j].outer;
            int threshold=outer==i?2*clearance-scale:clearance-at_cos[width[j]/2].hi;
            int t=radius[threshold+scale];
            for(auto& root:roots)for(int k=0;k<first[i+1]-first[i];k++){
                int mid=(block[i][j].bit^(outer==i?k:0))?half:0;
                root.phase[first[i]+k]={mid-t,mid+t};
            }
        }
    }
    bool ok=true;for(auto b:roots)if(!visit(b,0)){ok=false;break;}
    std::cout<<w<<" "<<ok<<" "<<nodes<<" "<<maxdepth<<"\n";
    return ok?0:1;
}
