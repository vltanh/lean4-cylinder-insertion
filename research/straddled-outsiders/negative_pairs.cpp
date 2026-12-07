// Two homogeneous exterior pairs with one common sign and three straddled singletons.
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
bool undirected_refine(array<int,7> v) {
    ++nodes;
    for(int x:v)if(x<0)return false;
    int mutual=3;
    for(int i:{0,1})for(int j:{2,3}){mutual &=compatible_signs(v[i],v[j]);if(!mutual)return false;}
    for(int i:{0,2})for(int j:{4,5,6})
        if(!(compatible_signs(v[i],v[j])&compatible_signs(v[i+1],v[j])))return false;
    for(int j:{4,5})for(int k=j+1;k<7;k++)
        if(!compatible_signs(v[j],v[k]))return false;
    int big=0,own=-1,dim=-1;
    for(int i:{0,2,4,5,6}) {
        auto&p=refined_boxes[v[i]].p;array<Range,3> dims{p.a,p.b,p.f};
        for(int d=0;d<3;d++)if(dims[d].hi-dims[d].lo>big){big=dims[d].hi-dims[d].lo;own=i;dim=d;}
    }
    if(big<8)return true;
    for(bool way:{false,true}){
        auto u=v;u[own]=child_box(v[own],dim,way);
        if(own==0||own==2)u[own+1]=child_box(v[own+1],dim,way);
        if(undirected_refine(u))return true;
    }
    return false;
}

bool survivor() {
    auto &ps=choices[0]; int n=base_boxes.size(),m=ps.size(),words=(m+63)/64;
    vector<Bits> partner(n,Bits(words)),pair_edges(m,Bits(words));
    for(int a=0;a<m;a++) {
        auto x=ps[a];
        for(int i=0;i<n;i++) if(!base_boxes[i].ext && (pair_signs[x.first][i]&pair_signs[x.second][i]))
            partner[i][a/64] |= uint64_t(1)<<(a%64);
        for(int b=a;b<m;b++){
            auto y=ps[b];
            if((pair_signs[x.first][y.first]&pair_signs[x.first][y.second]&pair_signs[x.second][y.first]&pair_signs[x.second][y.second])
               && possible_four({x.aligned_first,x.aligned_second,y.aligned_first,y.aligned_second},band>=60?15:4))
                pair_edges[a][b/64] |= uint64_t(1)<<(b%64);
        }
    }
    // Reflect across the plane of the pivot feet if necessary. At least two
    // of the three straddled feet may be taken on the positive branch.
    vector<int> pos,neg;
    for(int i=0;i<n;i++)if(!base_boxes[i].ext&&has_bit(partner[i]))(base_boxes[i].s>0?pos:neg).push_back(i);
    for(int i:pos)for(int j:pos) {
        if(i>j||!pair_signs[i][j])continue;
        vector<int> third=neg;
        for(int k:pos)if(k>=j)third.push_back(k);
        for(int k:third){
            if(!pair_signs[i][k]||!pair_signs[j][k])continue;
            Bits available(words);
            for(int d=0;d<words;d++)available[d]=partner[i][d]&partner[j][d]&partner[k][d];
            for(int d=0;d<words;d++)for(uint64_t bits=available[d];bits;bits&=bits-1){
                int a=d*64+__builtin_ctzll(bits);auto q=ps[a];
                for(int e=d;e<words;e++)for(uint64_t uv=available[e]&pair_edges[a][e];uv;uv&=uv-1){
                    int b=e*64+__builtin_ctzll(uv);auto r=ps[b];++assignments;
                    if(undirected_refine({q.aligned_first,q.aligned_second,r.aligned_first,r.aligned_second,i,j,k}))return true;
                }
            }
        }
    }
    return false;
}

int main(int argc,char**argv){
    if(argc!=2)return 2;
    band=atoi(argv[1]);
    if(band<49 || band>67 || !read_cover(146))return 2;
    locked_homogeneous_pairs=true;refined_boxes=base_boxes;prepare_pairs();
    if(survivor()){cout<<"unresolved"<<endl;return 1;}
    cerr<<choices[0].size()<<" pairs, "<<assignments<<" assignments, "<<nodes<<" nodes";
    cout<<"excluded"<<endl;
}
