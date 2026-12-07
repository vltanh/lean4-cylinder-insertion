// Evaluate an incoming pair at the other pivot, whose two outsiders are parallel.
#define CYLINDER_PAIRED_LIBRARY
#include "paired_order.cpp"
using Tuple=array<int,7>;
struct Endpoints { int left,right; };
vector<Endpoints> straddled_pairs;
int reversed(int m) { return ((m&1)<<1)|((m&2)>>1); }
int bracketed;
bool split_sides;
bool wide(int i,int j) {
    auto a=refined_boxes[i].p.f,b=refined_boxes[j].p.f;
    // The phase difference from an antipodal pair is |f_plus + f_minus|.
    int gap=bracketed==2 ? 600 : 896;
    return a.lo+b.lo<=gap && a.hi+b.hi>=-gap;
}
bool feasible(Tuple v,int length,int budget){
    if(length==7)++nodes;
    for(int i=0;i<length;i++)if(v[i]<0)return false;
    if(!wide(v[2],v[3]))return false;
    int m=3;for(int i:{0,1})for(int j:{2,3}){m&=compatible_signs(v[i],v[j]);if(!m)return false;}
    for(int j=4;j<length;j++){
        if(!(compatible_signs(v[0],v[j])&compatible_signs(v[1],v[j])))return false;
        int sign=compatible_signs(v[3],v[j]);if(j<4+bracketed)sign=reversed(sign);
        if(!(compatible_signs(v[2],v[j])&sign))return false;
        for(int k=4;k<j;k++)if(!compatible_signs(v[k],v[j]))return false;
    }
    if(!budget)return true;
    int big=0,who=-1,dim=-1;
    for(int i=0;i<length;i++)if(i!=1){
        auto&p=refined_boxes[v[i]].p;array<Range,3>d{p.a,p.b,p.f};
        for(int k=i==3?2:0;k<3;k++)if(d[k].hi-d[k].lo>big){big=d[k].hi-d[k].lo;who=i;dim=k;}
    }
    if(big<8)return true;
    for(bool side:{false,true}){
        auto child=v;child[who]=child_box(v[who],dim,side);
        if(who==0 || (who==2&&dim<2))child[who+1]=child_box(v[who+1],dim,side);
        if(feasible(child,length,budget-1))return true;
    }return false;
}
bool survivor(){
    auto permanent=refined_boxes.size();int n=base_boxes.size(),words=(n+63)/64;
    vector<Bits>A(choices[0].size(),Bits(words)),same(straddled_pairs.size(),Bits(words)),flip=same;
    for(int q=0;q<(int)choices[0].size();q++){
        auto a=choices[0][q];for(int i=0;i<n;i++)if(base_boxes[i].ext!=0&&(pair_signs[a.first][i]&pair_signs[a.second][i]))A[q][i/64]|=uint64_t(1)<<(i%64);
    }
    for(int q=0;q<(int)straddled_pairs.size();q++){
        auto b=straddled_pairs[q];for(int i=0;i<n;i++)if(base_boxes[i].ext!=0){
            if(pair_signs[b.left][i]&pair_signs[b.right][i])same[q][i/64]|=uint64_t(1)<<(i%64);
            if(pair_signs[b.left][i]&reversed(pair_signs[b.right][i]))flip[q][i/64]|=uint64_t(1)<<(i%64);
        }
    }
    for(int a=0;a<(int)A.size();a++)for(int b=0;b<(int)flip.size();b++){
        auto x=choices[0][a];auto y=straddled_pairs[b];
        if(!(pair_signs[x.first][y.left]&pair_signs[x.second][y.left]&pair_signs[x.first][y.right]&pair_signs[x.second][y.right]))continue;
        if(refined_boxes.size()>65000 || sign_cache.size()>500000){refined_boxes.erase(refined_boxes.begin()+permanent,refined_boxes.end());sign_cache.clear();child_cache.clear();}
        Tuple v{x.aligned_first,x.aligned_second,y.left,y.right,0,0,0};
        if(!feasible(v,4,12))continue;
        vector<int> changing,uniform;
        for(int d=0;d<words;d++){
            for(uint64_t m=A[a][d]&flip[b][d];m;m&=m-1){v[4]=64*d+__builtin_ctzll(m);if(feasible(v,5,6))changing.push_back(v[4]);}
            if(bracketed==2)for(uint64_t m=A[a][d]&same[b][d];m;m&=m-1)uniform.push_back(64*d+__builtin_ctzll(m));
        }
        for(int i:changing)for(int j:changing)if(i<=j&&pair_signs[i][j]){
            v[4]=i;v[5]=j;if(!feasible(v,6,8))continue;
            for(int k:(bracketed==3?changing:uniform))if((bracketed==2||k>=j)&&pair_signs[i][k]&&pair_signs[j][k]){
                int positive=(base_boxes[x.first].ext>0?2:0)+(base_boxes[i].ext>0)+(base_boxes[j].ext>0)+(base_boxes[k].ext>0);
                if(split_sides && positive!=2)continue;
                v[6]=k;++assignments;if(feasible(v,7,1000))return true;
            }
        }
    }
    return false;
}
int main(int argc,char**argv){
    if(argc!=4)return 2;band=atoi(argv[1]);bracketed=atoi(argv[2]);
    split_sides=string(argv[3])=="split";
    if((!split_sides && string(argv[3])!="negative") || (bracketed!=2 && bracketed!=3))return 2;
    if(split_sides ? (band<80||band>86) : (band<49||band>75))return 2;
    opposite_sides=split_sides;if(!read_cover(split_sides?131:146))return 2;refined_boxes=base_boxes;prepare_pairs();
    for(int i=0;i<(int)base_boxes.size();i++)if(!base_boxes[i].ext&&base_boxes[i].s>0)
        for(int j=0;j<(int)base_boxes.size();j++)if(!base_boxes[j].ext&&base_boxes[j].s<0){auto &a=base_boxes[i].p,&b=base_boxes[j].p;
            if(a.a.lo==b.a.lo&&a.a.hi==b.a.hi&&a.b.lo==b.b.lo&&a.b.hi==b.b.hi&&wide(i,j))straddled_pairs.push_back({i,j});}
    if(survivor()){cout<<"unresolved"<<endl;return 1;}
    cerr<<choices[0].size()<<" normalized, "<<straddled_pairs.size()<<" straddled placements, "<<assignments<<" assignments, "<<nodes<<" nodes";cout<<"excluded"<<endl;
}
