// Five straddled outsiders, including a parallel pair, and a second
// parallel pair with the same crossing sign at both ends of the pivot.
#define main six_outsider_main
#include "six_outsiders.cpp"
#undef main

struct SignedBox {
    Box box;
    int side;
};

struct DoubletBox {
    int first, second;
    Mask positive, negative;
};

bool parallel_clearance(const SignedBox &a, const SignedBox &b) {
    const auto phases = a.box.sf*b.box.sf;
    const auto transverse = a.box.cf*b.box.cf;
    const auto dot = a.side == b.side ? phases+transverse : phases-transverse;
    return 2*(scale-dot.lo)*scale >= square(chord_floor);
}

vector<SignedBox> homogeneous_boxes(int width) {
    vector<SignedBox> result;
    const auto sh = sine(width*grid,(width+1)*grid);
    const auto ch = cosine(width*grid,(width+1)*grid);
    for (int a=0; a<90; a+=10) {
        const Range bearing{a*grid,min(a+10,90)*grid};
        const auto midpoint = ch*sine(bearing.lo,bearing.hi);
        const auto extent = sh*cosine(bearing.lo,bearing.hi);
        for (int b=0; b<180; b+=15) {
            const Range inclination{b*grid,(b+15)*grid};
            for (int f=-90; f<90; f+=10) {
                const Range phase{f*grid,(f+10)*grid};
                if (magnitude(sine(phase.lo,phase.hi)-midpoint) < chord_floor+extent.lo)
                    continue;
                for (int sign : {-1,1})
                    result.push_back({Box(bearing,inclination,phase),sign});
            }
        }
    }
    return result;
}

bool same_direction_box(const Box &a,const Box &b) {
    return a.a.lo == b.a.lo && a.a.hi == b.a.hi &&
           a.b.lo == b.b.lo && a.b.hi == b.b.hi;
}

bool common_neighbors(const Mask &a,const Mask &b,const Mask &c) {
    for (size_t w=0; w<a.size(); w++)
        if (a[w]&b[w]&c[w]) return true;
    return false;
}

struct Refinement {
    vector<Node> boxes;
    unordered_map<uint64_t,bool> cache;
    uint64_t tested=0;
    int width;

    void split(int id,bool outer) {
        if(boxes[id].left!=-2)return;
        const auto current=boxes[id].box;
        array<Range,3> r{current.a,current.b,current.f};
        int axis=0;
        for(int k=1;k<3;k++) if(r[k].hi-r[k].lo>r[axis].hi-r[axis].lo)axis=k;
        const int lo=r[axis].lo,hi=r[axis].hi,mid=lo+4*((hi-lo)/8);
        if(mid<=lo||mid>=hi)abort();
        int children[2]={-1,-1};
        for(int side=0;side<2;side++){
            r[axis]=side?Range{mid,hi}:Range{lo,mid};
            const Box sub(r[0],r[1],r[2]);
            bool possible=pivot_possible(sub);
            if(outer){
                const auto x=cosine(width*grid,(width+1)*grid)*sine(sub.a.lo,sub.a.hi);
                const auto y=sine(width*grid,(width+1)*grid)*cosine(sub.a.lo,sub.a.hi);
                possible=magnitude(sub.sf-x)>=chord_floor+y.lo;
            }
            if(possible){
                children[side]=int(boxes.size());
                boxes.push_back({sub});
            }
        }
        boxes[id].left=children[0]; boxes[id].right=children[1];
    }

    bool pair(int i,int j,int si,int sj,bool both_outer){
        if(i>j){swap(i,j);swap(si,sj);}
        if(i<0||j<0||j>=(1<<30))abort();
        const uint64_t key=(uint64_t(i)<<34)|(uint64_t(j)<<4)|
                           ((si<0)<<2)|((sj<0)<<1)|both_outer;
        const auto it=cache.find(key);
        if(it!=cache.end())return it->second;
        const auto &a=boxes[i].box,&b=boxes[j].box;
        bool allowed=both_outer?parallel_clearance({a,si},{b,sj}):compatible(a,b,si,sj);
        if(cache.size()>6000000)cache.clear();
        cache.emplace(key,allowed);
        return allowed;
    }

    bool possible(const array<int,7> &ids,const array<int,7>& signs,int pos,int child){
        if(child<0)return false;
        // The first two and last two slots must each use the same direction.
        int mate=pos<2?1-pos:(pos>=5?11-pos:-1);
        if(mate>=0){
            const auto &a=boxes[child].box,&b=boxes[ids[mate]].box;
            if(max(a.a.lo,b.a.lo)>min(a.a.hi,b.a.hi)||
               max(a.b.lo,b.b.lo)>min(a.b.hi,b.b.hi))return false;
        }
        for(int j=0;j<7;j++)
            if(j!=pos&&!pair(child,ids[j],signs[pos],signs[j],pos>=5&&j>=5))return false;
        return true;
    }

    bool survives(array<int,7> ids,const array<int,7>& signs){
        ++tested;
        int widest=0;
        for(int id:ids)widest=max(widest,diameter(boxes[id].box));
        if(widest<8)return true;
        int pivot=-1;
        for(int k=0;k<7;k++){
            const int d=diameter(boxes[ids[k]].box);
            if(d<8||2*d<widest)continue;
            split(ids[k],k>=5);
            const int a=boxes[ids[k]].left,b=boxes[ids[k]].right;
            const bool left=possible(ids,signs,k,a), right=possible(ids,signs,k,b);
            if(!left&&!right)return false;
            if(!left||!right){ids[k]=left?a:b;return survives(ids,signs);}
            if(d==widest && pivot<0)pivot=k;
        }
        if(pivot<0)abort();
        const int basis=ids[pivot],a=boxes[basis].left,b=boxes[basis].right;
        ids[pivot]=a;
        if(survives(ids,signs))return true;
        ids[pivot]=b;
        return survives(ids,signs);
    }
};

bool grouped_five(const vector<Box> &straddled, int width) {
    auto outer = homogeneous_boxes(width);
    const size_t n = straddled.size(), words = (n+63)/64;
    vector<Mask> positive(n,Mask(words)), negative(n,Mask(words)), across(n,Mask(words));
    for (size_t i=0;i<n;i++) {
        if (straddled[i].a.hi-straddled[i].a.lo + straddled[i].f.hi-straddled[i].f.lo >= 44*grid)
            abort();
        for (size_t j=0;j<n;j++) {
            if (j>i && compatible(straddled[i],straddled[j],1,1)) {
                connect(positive[i],j); connect(positive[j],i);
            }
            if (j>i && compatible(straddled[i],straddled[j],-1,-1)) {
                connect(negative[i],j); connect(negative[j],i);
            }
            if (compatible(straddled[i],straddled[j],1,-1)) connect(across[i],j);
        }
    }
    vector<Mask> outer_pos(outer.size(),Mask(words)),outer_neg(outer.size(),Mask(words));
    for (size_t j=0;j<outer.size();j++)
        for (size_t i=0;i<n;i++) {
            const auto &b=outer[j];
            if (compatible(straddled[i],b.box,1,b.side)) connect(outer_pos[j],i);
            if (compatible(straddled[i],b.box,-1,b.side)) connect(outer_neg[j],i);
        }

    vector<DoubletBox> outside_pairs;
    for (size_t i=0;i<outer.size();i++)
        for (size_t j=i;j<outer.size();j++) {
            const auto &a=outer[i], &b=outer[j];
            if (!same_direction_box(a.box,b.box) || !parallel_clearance(a,b)) continue;
            const auto midpoint=cosine(width*grid,(width+1)*grid)*sine(a.box.a.lo,a.box.a.hi);
            const auto x=a.box.sf-midpoint,y=b.box.sf-midpoint;
            if ((x.lo>0 && y.hi<0)||(y.lo>0 && x.hi<0)) continue;
            DoubletBox candidate{int(i),int(j),Mask(words),Mask(words)};
            for(size_t w=0;w<words;w++){
                candidate.positive[w]=outer_pos[i][w]&outer_pos[j][w];
                candidate.negative[w]=outer_neg[i][w]&outer_neg[j][w];
            }
            outside_pairs.push_back(candidate);
        }

    Mask candidates_pos(words),candidates_neg(words),from_negative(words);
    Refinement refine;
    refine.width=width;
    for(const auto &b:straddled)refine.boxes.push_back({b});
    for(const auto &p:outer)refine.boxes.push_back({p.box});
    uint64_t count=0;
    for(size_t i=0;i<n;i++)
        for(size_t j=0;j<n;j++) {
            if(!same_direction_box(straddled[i],straddled[j]) ||
               !parallel_clearance({straddled[i],1},{straddled[j],-1})) continue;
            for(size_t w=0;w<words;w++) from_negative[w]=0;
            for(size_t k=0;k<n;k++)if(contains(across[k],j))connect(from_negative,k);
            for(const auto &outside:outside_pairs) {
                if(!contains(outside.positive,i)||!contains(outside.negative,j)) continue;
                for(size_t w=0;w<words;w++) {
                    candidates_pos[w]=outside.positive[w]&positive[i][w]&from_negative[w];
                    candidates_neg[w]=outside.negative[w]&negative[j][w]&across[i][w];
                }
                for(size_t u=0;u<words;u++)
                    for(Word A=candidates_pos[u];A;A&=A-1) {
                        size_t x=vertex_in(u,A);
                        for(size_t v=u;v<words;v++)
                            for(Word B=candidates_pos[v]&positive[x][v];B;B&=B-1) {
                                size_t y=vertex_in(v,B);
                                if(y<=x || !common_neighbors(candidates_neg,across[x],across[y])) continue;
                                for(size_t w=0;w<words;w++)
                                    for(Word C=candidates_neg[w]&across[x][w]&across[y][w];C;C&=C-1) {
                                        size_t z=vertex_in(w,C); ++count;
                                        int a=outside.first,b=outside.second;
                                        if(refine.survives({int(i),int(j),int(x),int(y),int(z),
                                               int(n)+a,int(n)+b},{1,-1,1,1,-1,outer[a].side,outer[b].side}))
                                            return true;
                                    }
                            }
                    }
            }
        }
    cerr<<count<<" candidates, "<<refine.tested<<" refinement nodes\n";
    return false;
}

int main(int argc,char** argv) {
    if (argc != 2) return 2;
    halfwidth = atoi(argv[1]);
    if (halfwidth < 63 || halfwidth > 89) return 2;
    int angular_grid;
    Z fixed_scale;
    if (!(cin >> angular_grid >> fixed_scale) || angular_grid != grid || fixed_scale != scale)
        return 2;
    for (int i = 0; i <= half; ++i) {
        Z low, high;
        if (!(cin >> low >> high) || low > high || low < 0 || high > scale) return 2;
        sine_table.push_back({low,high});
    }
    int count;
    if (!(cin >> count) || count < 1 || count > 50000) return 2;
    vector<Box> boxes;
    for (int i = 0; i < count; ++i) {
        int a, b, c, d, e, f;
        if (!(cin >> a >> b >> c >> d >> e >> f)) return 2;
        if (a > b || c > d || e > f || a < -41*grid || b > 41*grid ||
            c < 0 || d > 180*grid || e < -14*grid || f > 14*grid) return 2;
        for (int value : {a,b,c,d,e,f}) if (value % 4 != 0) return 2;
        boxes.emplace_back(Range{a,b},Range{c,d},Range{e,f});
    }
    bool kept=grouped_five(boxes,halfwidth);
    cout << count << " boxes, " << (kept ? "unresolved" : "excluded") << "\n";
    return kept ? 1 : 0;
}
