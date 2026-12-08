// One homogeneous pair and one pair of width at least 99 degrees, with prescribed exterior signs.
#define CYLINDER_PAIRED_LIBRARY
#include "paired_order.cpp"

int straddled;
bool incoming_pair;
bool compatible_subpairs(array<int,4> ids,int depth){
    for(int i:ids)if(i<0)return false;
    if(!mixed_width(1,refined_boxes[ids[2]].p,refined_boxes[ids[3]].p))return false;
    int mask=3;
    for(int i:{0,1})for(int j:{2,3}){mask &= compatible_signs(ids[i],ids[j]);if(!mask)return false;}
    if(depth==0)return true;
    int largest=0,own=-1,dim=-1;
    for(int i:{0,2,3}){
        auto &b=refined_boxes[ids[i]].p;array<Range,3> ds{b.a,b.b,b.f};
        for(int d=i==3?2:0;d<3;d++)if(ds[d].hi-ds[d].lo>largest){largest=ds[d].hi-ds[d].lo;own=i;dim=d;}
    }
    if(largest<8)return true;
    for(bool way:{false,true}){
        auto next=ids;next[own]=child_box(ids[own],dim,way);
        if(own==0||(own==2&&dim<2))next[own+1]=child_box(ids[own+1],dim,way);
        if(compatible_subpairs(next,depth-1))return true;
    }
    return false;
}
bool free_refine(array<int,7> v) {
    ++nodes;
    for(int i:v)if(i<0)return false;
    if(!mixed_width(1,refined_boxes[v[2]].p,refined_boxes[v[3]].p))return false;
    int same=3;
    for(int i:{0,1})for(int j:{2,3}){same &=compatible_signs(v[i],v[j]);if(!same)return false;}
    for(int j:{4,5,6}){
        if(!(compatible_signs(v[0],v[j])&compatible_signs(v[1],v[j])))return false;
        if(!compatible_signs(v[2],v[j]) || !compatible_signs(v[3],v[j]))return false;
    }
    for(int i:{4,5})for(int j=i+1;j<7;j++)if(!compatible_signs(v[i],v[j]))return false;
    int big=0,own=-1,dim=-1;
    for(int i:{0,2,3,4,5,6}){
        auto &p=refined_boxes[v[i]].p;array<Range,3> dims{p.a,p.b,p.f};
        for(int d=(i==3?2:0);d<3;d++)if(dims[d].hi-dims[d].lo>big){big=dims[d].hi-dims[d].lo;own=i;dim=d;}
    }
    if(big<8)return true;
    for(bool way:{false,true}){
        auto q=v;q[own]=child_box(v[own],dim,way);
        if(own==0||(own==2&&dim<2))q[own+1]=child_box(v[own+1],dim,way);
        if(free_refine(q))return true;
    }
    return false;
}
bool survivor() {
    int n=base_boxes.size();
    array<array<vector<Bits>,2>,3> partners;
    array<vector<int>,3> singles;
    for(int ix=0;ix<3;ix++){
        for(int g:{0,1}){
            partners[ix][g].assign(n,Bits((choices[g].size()+63)/64));
            for(int q=0;q<(int)choices[g].size();q++){
                auto p=choices[g][q];
                for(int j=0;j<n;j++){
                    auto &b=base_boxes[j];
                    int exterior_sign = incoming_pair ? 1 : -1;
                    if (ix < straddled ? b.ext != 0 : b.ext != exterior_sign) continue;
                    if((ix==0 || (straddled==3&&ix==1))&&b.s<0)continue;
                    int first=pair_signs[p.first][j], second=pair_signs[p.second][j];
                    if(g==1 ? (!first || !second) : !(first&second))continue;
                    partners[ix][g][j][q/64]|=uint64_t(1)<<(q%64);
                }
            }
        }
        for(int i=0;i<n;i++)if(has_bit(partners[ix][0][i])&&has_bit(partners[ix][1][i]))singles[ix].push_back(i);
    }
    vector<Bits> pairs(choices[0].size(),Bits((choices[1].size()+63)/64));
    for(int a=0;a<(int)choices[0].size();++a)for(int b=0;b<(int)choices[1].size();++b) {
        auto x=choices[0][a], y=choices[1][b];
        bool allowed_sides = incoming_pair ? base_boxes[y.first].ext == -1
                                           : base_boxes[y.first].ext != base_boxes[x.first].ext;
        if(allowed_sides && (pair_signs[x.first][y.first]&pair_signs[x.second][y.first]&pair_signs[x.first][y.second]&pair_signs[x.second][y.second]) && compatible_subpairs({x.aligned_first,x.aligned_second,y.first,y.second},16))
            pairs[a][b/64]|=uint64_t(1)<<(b%64);
    }
    for(int i:singles[0])for(int j:singles[1]){
        if(!pair_signs[i][j])continue;
        if(base_boxes[j].s>0&&i>j)continue;
        for(int k:singles[2]){
            if(!pair_signs[i][k]||!pair_signs[j][k]||(straddled==3&&base_boxes[k].s>0&&j>k))continue;
            array<Bits,2> avail;
            for(int g:{0,1}){
                avail[g].resize(partners[0][g][i].size());
                for(int d=0;d<(int)avail[g].size();d++)avail[g][d]=partners[0][g][i][d]&partners[1][g][j][d]&partners[2][g][k][d];
            }
            if(!has_bit(avail[1]))continue;
            for(int d=0;d<(int)avail[0].size();d++)for(uint64_t bits=avail[0][d];bits;bits&=bits-1){
                int a=64*d+__builtin_ctzll(bits);auto p=choices[0][a];
                for(int e=0;e<(int)avail[1].size();e++)for(uint64_t bs=avail[1][e]&pairs[a][e];bs;bs&=bs-1){
                    int b=64*e+__builtin_ctzll(bs);auto q=choices[1][b];++assignments;
                    if(free_refine({p.aligned_first,p.aligned_second,q.first,q.second,i,j,k}))return true;
                }
            }
        }
    }
    return false;
}
int main(int argc,char**argv){
    if (argc != 3 && argc != 4) return 2;
    incoming_pair = argc == 4;
    if (incoming_pair && string(argv[3]) != "incoming") return 2;
    band=atoi(argv[1]);straddled=atoi(argv[2]);
    int lowest_band = incoming_pair && straddled == 3 ? 76 : 80;
    int highest_band = !incoming_pair && straddled == 3 ? 89 : 86;
    if ((straddled != 2 && straddled != 3) || band < lowest_band || band > highest_band) return 2;
    opposite_sides = !incoming_pair;
    mixed_family = true;
    lock_first_phase = true;
    if(!read_cover(131))return 2;
    refined_boxes=base_boxes;prepare_pairs();
    if(survivor()){cout<<"unresolved"<<endl;return 1;}
    cerr<<assignments<<" coarse assignments, "<<nodes<<" nodes";cout<<"excluded"<<endl;
}
