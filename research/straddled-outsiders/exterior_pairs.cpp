// Exterior capacity of two normalized pairs and additional negative singleton feet.
#define CYLINDER_PAIRED_LIBRARY
#include "paired_order.cpp"

bool possible_four(array<int,4> ids, int depth) {
    for(int id:ids)if(id<0)return false;
    int mask=3;
    for(int i:{0,1})for(int j:{2,3}){
        mask &= compatible_signs(ids[i],ids[j]);if(!mask)return false;
    }
    if(depth==0)return true;
    int largest=0,own=-1,dim=-1;
    for(int i:{0,2}){
        auto &b=refined_boxes[ids[i]].p;
        array<Range,3> coordinates{b.a,b.b,b.f};
        for(int d=0;d<3;d++)if(coordinates[d].hi-coordinates[d].lo>largest){
            largest=coordinates[d].hi-coordinates[d].lo;own=i;dim=d;
        }
    }
    if(largest<8)return true;
    for(bool side:{false,true}){
        auto child=ids;
        child[own]=child_box(ids[own],dim,side);
        child[own+1]=child_box(ids[own+1],dim,side);
        if(possible_four(child,depth-1))return true;
    }
    return false;
}
int total;
bool outer_refine(vector<int> v){
    ++nodes;
    for(int id:v)if(id<0)return false;
    int mutual=3;
    for(int i:{0,1})for(int j:{2,3}){mutual&=compatible_signs(v[i],v[j]);if(!mutual)return false;}
    for(int j=4;j<(int)v.size();j++){
        for(int i:{0,2})if(!(compatible_signs(v[i],v[j])&compatible_signs(v[i+1],v[j])))return false;
        for(int k=4;k<j;k++)if(!compatible_signs(v[k],v[j]))return false;
    }
    int big=0,own=-1,dim=-1;
    for(int i=0;i<(int)v.size();i++)if(i!=1&&i!=3) {
        auto&p=refined_boxes[v[i]].p;array<Range,3> dims{p.a,p.b,p.f};
        for(int d=0;d<3;d++)if(dims[d].hi-dims[d].lo>big){big=dims[d].hi-dims[d].lo;own=i;dim=d;}
    }
    if(big<8)return true;
    for(bool way:{false,true}){
        auto u=v;u[own]=child_box(v[own],dim,way);
        if(own==0||own==2)u[own+1]=child_box(v[own+1],dim,way);
        if(outer_refine(u))return true;
    }
    return false;
}
int shard=0,shards=1;
size_t permanent;
void trim() {
    if(refined_boxes.size()>60000 || sign_cache.size()>400000) {
        refined_boxes.erase(refined_boxes.begin()+permanent,refined_boxes.end());
        sign_cache.clear();child_cache.clear();
    }
}
bool survivor(){
    auto &pairs=choices[0];int n=base_boxes.size(),words=(n+63)/64;
    vector<Bits> extra(pairs.size(),Bits(words));
    for(int a=0;a<(int)pairs.size();a++){
        auto x=pairs[a];
        for(int i=0;i<n;i++)if(base_boxes[i].ext==-1&&(pair_signs[x.first][i]&pair_signs[x.second][i]))extra[a][i/64]|=uint64_t(1)<<(i%64);
    }
    permanent=refined_boxes.size();
    for(int a=shard;a<(int)pairs.size();a+=shards)for(int b=a;b<(int)pairs.size();b++){
        trim();
        auto x=pairs[a],y=pairs[b];
        if(!(pair_signs[x.first][y.first]&pair_signs[x.first][y.second]&pair_signs[x.second][y.first]&pair_signs[x.second][y.second]))continue;
        if(!possible_four({x.aligned_first,x.aligned_second,y.aligned_first,y.aligned_second},15))continue;
        vector<int> candidates;
        for(int d=0;d<words;d++)for(uint64_t mask=extra[a][d]&extra[b][d];mask;mask&=mask-1)candidates.push_back(d*64+__builtin_ctzll(mask));
        for(int i:candidates){
            trim();
            vector<int> v={x.aligned_first,x.aligned_second,y.aligned_first,y.aligned_second,i};
            if(total==5){assignments++;if(outer_refine(v))return true;}
            else for(int j:candidates)if(j>=i&&pair_signs[i][j]) {
                ++assignments;v.push_back(j);if(outer_refine(v))return true;v.pop_back();
            }
        }
    }
    return false;
}
int main(int argc,char**argv){
    if(argc!=5) return 2;
    shard=atoi(argv[3]);shards=atoi(argv[4]);
    if(shard<0 || shard>=shards || shards>128)return 2;total=atoi(argv[2]);if(total!=5 && total!=6)return 2;
    band=atoi(argv[1]);if(band<49 || band>68 || !read_cover(146))return 2;
    locked_homogeneous_pairs=true;refined_boxes=base_boxes;prepare_pairs();
    if(survivor()){cout<<"unresolved"<<endl;return 1;}
    cerr<<choices[0].size()<<" pairs, "<<assignments<<" assignments, "<<nodes<<" nodes";
    cout<<"excluded"<<endl;
}
