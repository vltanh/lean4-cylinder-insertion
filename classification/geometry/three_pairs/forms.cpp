#include <set>
// C++17. Read canonical masks on standard input. Output a survivor matrix in CSV.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <map>
#include <numeric>
#include <vector>

using Mask = std::uint64_t;
using namespace std;

struct Group {
    vector<int> member;
    array<int, 9> polarity{};
    bool valid = true;
};
struct Relation {
    bool valid = false;
    int far_first = 0, far_second = 0;
    bool long_first = false, long_second = false, segregated = false;
};
const int width_bound[] = {360,208,199,174,135};
int index_of(int i,int j) { if(i>j)swap(i,j);return j*(j-1)/2+i; }
int sign_of(Mask mask,int i,int j) {return (mask>>index_of(i,j))&1 ? -1 : 1;}

Relation relation(const Group& a,const Group& b,Mask mask){
    int n=a.member.size(), m=b.member.size();
    int s[4][4]{};
    for(int i=0;i<n;++i)for(int j=0;j<m;++j){
        int u=a.member[i],v=b.member[j];
        s[i][j]=a.polarity[u]*b.polarity[v]*sign_of(mask,u,v);
    }
    int far_a=0,far_b=0;
    for(int i=0;i<n;++i)for(int k=0;k<i;++k)for(int j=0;j<m;++j)
        if(s[i][j]!=s[k][j])far_a|=1<<index_of(i,k);
    for(int j=0;j<m;++j)for(int k=0;k<j;++k)for(int i=0;i<n;++i)
        if(s[i][j]!=s[i][k])far_b|=1<<index_of(j,k);
    if((far_a && far_b)||(far_a && m>2)||(far_b && n>2))return {};
    return {true,far_a,far_b,bool(far_b && n==2),bool(far_a && m==2),!far_a && !far_b};
}

// Difference constraints in degrees, enclosing every possible circular configuration.
bool circle_possible(int n,int far,bool long_pair,int cap){
    static map<array<int,4>,bool> cache;
    array<int,4> key{n,far,long_pair,cap};
    auto search=cache.find(key);
    if(search!=cache.end())return search->second;
    vector<int> order(n);
    iota(order.begin(),order.end(),0);
    do{
        int upper[4][4]{};
        for(int i=0;i<n;++i)for(int j=i+1;j<n;++j){
            int edge=1<<index_of(order[i],order[j]);
            int gap=long_pair ? 152 : ((far&edge) ? 99 : 45);
            upper[i][j]=360-gap;
            upper[j][i]=-gap;
        }
        upper[0][n-1]=min(upper[0][n-1],cap);
        for(int k=0;k<n;++k)for(int i=0;i<n;++i)for(int j=0;j<n;++j)
            upper[i][j]=min(upper[i][j],upper[i][k]+upper[k][j]);
        bool feasible=true;
        for(int i=0;i<n;++i)if(upper[i][i]<0)feasible=false;
        if(feasible)return cache[key]=true;
    }while(next_permutation(order.begin(),order.end()));
    return cache[key]=false;
}

int minimum_span(int n,int far,bool long_pair){
    static map<array<int,3>,int> cache;
    array<int,3> key{n,far,long_pair};
    auto it=cache.find(key);if(it!=cache.end())return it->second;
    int low=-1,high=360;
    while(low+1<high){
        int mid=(low+high)/2;
        if(circle_possible(n,far,long_pair,mid))high=mid;else low=mid;
    }
    return cache[key]=high;
}

// cap_cos[w] is an integer upper bound for 10^6 cos(w*pi/360), w in [0,360].
#include "cap_cos.h"
int cap_upper(int neighbor_span){
    static array<int,361> lookup{};
    if(lookup[neighbor_span])return lookup[neighbor_span];
    int cap=0;
    while(cap<360 && cap_cos[cap+1]+cap_cos[neighbor_span]>=765000)++cap;
    return lookup[neighbor_span]=min(360,cap+1);
}


using Perm=array<int,9>;
bool horizontal_heights(const vector<int>& horizontal,const vector<Group>& groups,const Perm& perm,Mask mask){
    int fixed=-1;for(int v=0;v<9;v++)if(perm[v]==v)fixed=v;
    int pairs=horizontal.size()*(horizontal.size()-1)/2;
    for(int orientation=0;orientation<(1<<pairs);orientation++){
        // Node 9 is the zero height. All heights are scaled by 1000.
        std::int64_t ub[10][10];
        for(int i=0;i<10;i++)for(int j=0;j<10;j++)ub[i][j]=(i==j?0:100000);
        ub[9][fixed]=1000;ub[fixed][9]=-1000;
        for(int g:horizontal){
            for(int v:groups[g].member)if(v!=fixed){
                ub[v][9]=924;ub[9][v]=((g>>fixed)&1)?708:924;
                ub[v][perm[v]]=ub[perm[v]][v]=0;
            }
        }
        for(int i=0;i<(int)horizontal.size();i++)for(int j=0;j<i;j++){
            const auto& a=groups[horizontal[i]];const auto& b=groups[horizontal[j]];
            int orient=orientation&(1<<index_of(i,j)) ? -1 : 1;
            for(int u:a.member)for(int v:b.member){
                int sign=orient*a.polarity[u]*b.polarity[v]*sign_of(mask,u,v);
                if(sign>0)ub[u][v]=-765;else ub[v][u]=-765;
            }
        }
        for(int k=0;k<10;k++)for(int i=0;i<10;i++)for(int j=0;j<10;j++)
            ub[i][j]=min(ub[i][j],ub[i][k]+ub[k][j]);
        bool ok=true;for(int i=0;i<10;i++)if(ub[i][i]<0)ok=false;
        if(ok)return true;
    }
    return false;
}


struct Search{
    Mask mask;
    bool require_symmetry;
    const vector<Perm>& perms;
    vector<Group> groups;
    vector<vector<Relation>> rel;
    vector<int> chosen;
    bool symmetric(){
        array<bool,512> member{};for(int g:chosen)member[g]=true;
        for(const auto& perm:perms){
            int horizontal_count=0,max_swapped=0;
            vector<int> horizontal;
            bool ok=true;
            for(int g:chosen){
                const auto& a=groups[g];
                int other=0;for(int v:a.member)other|=1<<perm[v];
                if(!member[other]){ok=false;break;}
                if(other!=g){
                    if(!rel[g][other].segregated){ok=false;break;}
                    max_swapped=max(max_swapped,(int)a.member.size());
                    continue;
                }
                int root=a.member.front();
                int type=a.polarity[root]*a.polarity[perm[root]];
                for(int v:a.member)if(a.polarity[v]*a.polarity[perm[v]]!=type)ok=false;
                if(type==1){
                    if(a.member.size()>1 && std::any_of(a.member.begin(),a.member.end(),[&](int v){return perm[v]==v;})){
                        ok=false;break; // A horizontal exchanged pair parallel to the pole line.
                    }
                    horizontal.push_back(g);
                    horizontal_count+=a.member.size();
                }else{
                    ok=false;break; // A stabilized vertical bundle contains a forbidden vertical pair.
                }
            }
            // Seven directions cannot be coplanar. Two horizontal exchanged
            // pairs must occupy distinct direction classes different from the fixed line.
            if(!ok || horizontal_count>=5 || 2*max_swapped>=7)continue;
            if(horizontal_heights(horizontal,groups,perm,mask))return true;
        }
        return false;
    }
    bool metric(){
        int k=chosen.size();
        vector<int> far(k),isolated(k),segregated_multiple(k),splitting_lines(k),cap(k,360);
        vector<bool> long_pair(k);
        for(int i=0;i<k;i++)for(int j=0;j<i;j++){
            const auto& r=rel[chosen[i]][chosen[j]];
            int n=groups[chosen[i]].member.size(),m=groups[chosen[j]].member.size();
            far[i]|=r.far_first;far[j]|=r.far_second;
            if(n==3 && r.far_first)splitting_lines[i]+=m;
            if(m==3 && r.far_second)splitting_lines[j]+=n;
            auto record_isolate=[&](int index,int size,int edges){
                if(size!=3 || !edges)return;
                for(int v=0;v<3;v++){
                    int a=(v+1)%3,b=(v+2)%3;
                    if((edges&(1<<index_of(v,a))) && (edges&(1<<index_of(v,b))))isolated[index]|=1<<v;
                }
            };
            record_isolate(i,n,r.far_first);record_isolate(j,m,r.far_second);
            if(r.long_first)long_pair[i]=true;
            if(r.long_second)long_pair[j]=true;
            if(r.segregated){
                cap[i]=min(cap[i],width_bound[m]);cap[j]=min(cap[j],width_bound[n]);
                if(m>=2)segregated_multiple[i]++;
                if(n>=2)segregated_multiple[j]++;
            }
        }
        if(k==5 && groups[chosen[0]].member.size()==3 && groups[chosen[1]].member.size()==2 &&
           groups[chosen[2]].member.size()==2 && splitting_lines[0]>0)return false; // Exact 32211 splitter subcases.
        if(k==6 && groups[chosen[0]].member.size()==3 && groups[chosen[1]].member.size()==2 &&
           !rel[chosen[0]][chosen[1]].segregated)return false; // Exact 321111 middle-doublet exclusion.
        bool one_triple_three_pairs=k==4 && groups[chosen[0]].member.size()==3 && groups[chosen[1]].member.size()==2;
        if(one_triple_three_pairs && *std::min_element(segregated_multiple.begin(),segregated_multiple.end())!=3)return false;
        for(int i=0;i<k;i++){
            if(splitting_lines[i]>4)return false; // At most two on either side of the triple transverse plane.
            if(isolated[i]==7 || (isolated[i] && segregated_multiple[i]>=2))return false;
            if(isolated[i]&(isolated[i]-1))return false; // Exact three-splitter certificate.
        }
        bool two_triples=k==5 && groups[chosen[0]].member.size()==3 && groups[chosen[1]].member.size()==3;
        if(two_triples && ((far[0] && far[1]) || far[0]==7 || far[1]==7))return false;
        if(two_triples){
            for(int i:{0,1}){
                int split=0;
                for(int j=2;j<5;j++)if(rel[chosen[i]][chosen[j]].far_first)++split;
                if(split==3)return false; // See the all-split 33111 certificate.
            }
        }
        bool fixed_32211=k==5 && groups[chosen[0]].member.size()==3 &&
                         groups[chosen[1]].member.size()==2 && groups[chosen[2]].member.size()==2;
        if(fixed_32211){
            cap[0]=90; // The universally segregated triple can be compressed.
            for(int doublet:{1,2}){
                bool first=rel[chosen[doublet]][chosen[3]].far_first;
                bool second=rel[chosen[doublet]][chosen[4]].far_first;
                if(first!=second)return false; // An unsplit singleton could not clear the other doublet.
            }
        }
        vector<int> span(k);
        for(int i=0;i<k;i++){
            int n=groups[chosen[i]].member.size();
            if(!circle_possible(n,far[i],long_pair[i],cap[i]))return false;
            span[i]=minimum_span(n,far[i],long_pair[i]);
        }
        for(int i=0;i<k;i++)for(int j=0;j<i;j++)if(rel[chosen[i]][chosen[j]].segregated){
            if(cap_cos[span[i]]+cap_cos[span[j]]<765000)return false;
            cap[i]=min(cap[i],cap_upper(span[j]));cap[j]=min(cap[j],cap_upper(span[i]));
        }
        auto arc_safe=[&](int i,int j){
            int n=groups[chosen[i]].member.size();
            if(n==1)return true;
            if(cap[i]>=180)return false;
            int pair_cap=cap_upper(span[j]);
            return pair_cap<180 || cap[i]-(n-2)*45<360-pair_cap;
        };
        // A sufficiently wide common segregated anchor forces any two doublets to segregate.
        for(int i=0;i<k;i++){
            if(span[i]<90)continue;
            for(int j=0;j<k;j++){
                if(groups[chosen[j]].member.size()!=2 || !rel[chosen[i]][chosen[j]].segregated ||
                   !arc_safe(i,j) || !arc_safe(j,i))continue;
                for(int t=0;t<j;t++){
                    if(groups[chosen[t]].member.size()!=2 || !rel[chosen[i]][chosen[t]].segregated ||
                       !arc_safe(i,t) || !arc_safe(t,i))continue;
                    if(!rel[chosen[j]][chosen[t]].segregated)return false;
                }
            }
        }
        for(int i=0;i<k;i++){
            if(span[i]>cap[i])return false;
            for(int j=0;j<i;j++)for(int t=0;t<j;t++){
                if(span[i]+span[j]+span[t]<225)continue;
                if(rel[chosen[i]][chosen[j]].segregated && rel[chosen[i]][chosen[t]].segregated && rel[chosen[j]][chosen[t]].segregated &&
                   arc_safe(i,j) && arc_safe(i,t) && arc_safe(j,i) && arc_safe(j,t) && arc_safe(t,i) && arc_safe(t,j))return false;
            }
        }
        return !require_symmetry||symmetric();
    }
    bool visit(const vector<int>& part,int depth,int remaining){
        if(depth==(int)part.size())return metric();
        int n=part[depth];
        if(n==1){
            int old=chosen.size();
            for(int i=0;i<9;i++)if(remaining&(1<<i)){
                int singleton=1<<i;
                for(int g:chosen)if(!rel[singleton][g].valid){chosen.resize(old);return false;}
                chosen.push_back(singleton);
            }
            bool ok=metric();chosen.resize(old);return ok;
        }
        for(int g=remaining;g;g=(g-1)&remaining){
            if(groups[g].member.size()!=size_t(n)||!groups[g].valid)continue;
            if(depth && part[depth-1]==n && g>=chosen.back())continue;
            bool ok=true;for(int h:chosen)if(!rel[g][h].valid){ok=false;break;}
            if(!ok)continue;
            chosen.push_back(g);ok=visit(part,depth+1,remaining^g);chosen.pop_back();
            if(ok)return true;
        }
        return false;
    }
    Search(Mask mask,int common_sign,const vector<Perm>& choices,bool symmetric_only):mask(mask),require_symmetry(symmetric_only),perms(choices),groups(512),rel(512,vector<Relation>(512)){
        for(int g=1;g<512;g++){
            auto& a=groups[g];
            for(int i=0;i<9;i++)if(g&(1<<i))a.member.push_back(i);
            if(a.member.size()>4){a.valid=false;continue;}
            int root=a.member[0];a.polarity[root]=1;
            for(int v:a.member)if(v!=root)a.polarity[v]=common_sign*sign_of(mask,root,v);
            for(int u:a.member)for(int v:a.member)if(u<v && a.polarity[u]*a.polarity[v]*sign_of(mask,u,v)!=common_sign)a.valid=false;
        }
        for(int g=1;g<512;g++)if(groups[g].valid)
            for(int h=(511^g);h;h=(h-1)&(511^g))if(h<g && groups[h].valid){
                Relation r=relation(groups[g],groups[h],mask);
                rel[g][h]=r;swap(r.far_first,r.far_second);swap(r.long_first,r.long_second);rel[h][g]=r;
            }
    }
};

void partitions(int value,int remaining,vector<int> active,vector<vector<int>>& all){
    if(!remaining){all.push_back(active);return;}
    for(int n=min(value,remaining);n>=1;--n){auto next=active;next.push_back(n);partitions(n,remaining-n,next,all);}
}
void enumerate_forms(Search& search, int available, set<Mask>& found){
    const int depth=search.chosen.size();
    if(depth==6){
        if(!search.metric())return;
        vector<int> vertices,orientations;
        for(int g:search.chosen)for(int v:search.groups[g].member){
            vertices.push_back(v);
            orientations.push_back(search.groups[g].polarity[v]);
        }
        Mask result=0;
        for(int j=1;j<9;j++)for(int i=0;i<j;i++)
            if(sign_of(search.mask,vertices[i],vertices[j])*orientations[i]*orientations[j]<0)
                result|=Mask{1}<<index_of(i,j);
        found.insert(result);
        return;
    }
    for(int g=available;g;g=(g-1)&available){
        if(search.groups[g].member.size()!=(depth>=3?1:2)||!search.groups[g].valid)continue;
        if(depth>0 && depth!=3 && g>=search.chosen.back())continue;
        bool ok=true;
        for(int h:search.chosen)if(!search.rel[g][h].valid)ok=false;
        if(!ok)continue;
        search.chosen.push_back(g);
        enumerate_forms(search,available^g,found);
        search.chosen.pop_back();
    }
}
int main(){
    Mask mask;int id=0; const vector<Perm> perms;
    cout<<"branch,grouped_mask\n";
    while(cin>>mask){
        set<Mask> found;
        for(int common:{-1,1}){
            Search search(mask,common,perms,false);
            enumerate_forms(search,511,found);
        }
        for(Mask m:found)cout<<id<<","<<m<<"\n";
        ++id;
    }
    return id!=1024;
}
