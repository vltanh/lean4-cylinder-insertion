// Interval search for two exterior pairs and three singletons at a common pivot.
#define CYLINDER_INCOMING_LIBRARY
#include "two_incoming.cpp"

struct AlignedPair {
    int first, second;
    int aligned_first, aligned_second;
};

array<vector<AlignedPair>,2> choices;
using Bits = vector<uint64_t>;

int with_phase(int vertex, Range phase) {
    auto b = base_boxes[vertex];
    if (phase.lo == b.p.f.lo && phase.hi == b.p.f.hi) return vertex;
    int result = refined_boxes.size();
    refined_boxes.push_back({Box(b.p.a, b.p.b, phase), b.s, b.ext});
    return result;
}

// With opposite exterior signs, each nonpivot pair has one common sign at P.
// The second pair either has a 99-degree floor or is homogeneous and normalized.
bool opposite_sides = false;

void prepare_pairs() {
    for (int i = 0; i < (int)base_boxes.size(); ++i) {
        const auto &a = base_boxes[i];
        if (!a.ext) continue;
        for (int j = 0; j < (int)base_boxes.size(); ++j) {
            const auto &b = base_boxes[j];
            if (!b.ext || a.p.a.lo != b.p.a.lo || a.p.a.hi != b.p.a.hi
                || a.p.b.lo != b.p.b.lo || a.p.b.hi != b.p.b.hi) continue;
            if (a.ext != b.ext) {
                if (opposite_sides || !mixed_family || !mixed_width(1,a.p,b.p)) continue;
                array<const Box*,6> fixed{};
                fixed[1]=&a.p;
                if (possible_tilts(fixed)) choices[1].push_back({i,j,i,j});
            } else if (opposite_sides || a.ext == -1) {
                if (opposite_sides && mixed_family && mixed_width(1,a.p,b.p))
                    choices[1].push_back({i,j,i,j});
                Range phase{max(a.p.f.lo, b.p.f.lo-45*grid), min(a.p.f.hi, b.p.f.hi-45*grid)};
                if (phase.lo > phase.hi) continue;
                int first=with_phase(i,phase), second=with_phase(j,{phase.lo+45*grid,phase.hi+45*grid});
                choices[0].push_back({i,j,first,second});
                if (!mixed_family) choices[1].push_back({i,j,first,second});
            }
        }
    }
}

bool has_bit(const Bits &bits) {
    return any_of(bits.begin(), bits.end(), [](uint64_t value){ return value != 0; });
}


// The determinant depends only on direction boxes. Neither nonpivot pair
// straddles the other, so outsider triples cannot have nested-pair tilt tests.
vector<int> direction_id;
vector<int> direction_box;
vector<uint8_t> determinant_masks;

void index_directions() {
    map<array<int,4>,int> ids;
    for (int i=0; i<(int)base_boxes.size(); ++i) {
        const auto &p=base_boxes[i].p;
        auto [i_id, added]=ids.try_emplace({p.a.lo,p.a.hi,p.b.lo,p.b.hi},ids.size());
        direction_id.push_back(i_id->second);
        if (added) direction_box.push_back(i);
    }
    auto n=ids.size();
    determinant_masks.resize(n*n*n);
}

bool possible_triangle(int g,int i,int h,int j,int k,int l) {
    auto n=direction_box.size();
    auto key=(direction_id[i]*n + direction_id[j])*n + direction_id[l];
    auto &mask=determinant_masks[key];
    if (!mask) {
        const auto &a=base_boxes[i].p, &b=base_boxes[j].p, &c=base_boxes[l].p;
        auto det=a.cb*b.sb*c.sb*sine(c.a.lo-b.a.hi,c.a.hi-b.a.lo)
                +b.cb*c.sb*a.sb*sine(a.a.lo-c.a.hi,a.a.hi-c.a.lo)
                +c.cb*a.sb*b.sb*sine(b.a.lo-a.a.hi,b.a.hi-a.a.lo);
        mask=interval_sign(det.lo,det.hi);
    }
    int sign=order_orientation*order[g][h][k]*orientation(g,i)*orientation(h,j)*orientation(k,l);
    return mask & sign_mask(sign);
}

bool survives_sense() {
    int n = base_boxes.size();
    array<array<vector<Bits>,2>,3> partner;
    array<vector<int>,3> singletons;
    for (int h = 0; h < 3; ++h) {
        for (int g = 0; g < 2; ++g) {
            int words = (choices[g].size()+63)/64;
            partner[h][g].assign(n, Bits(words));
            bool middle=crossing[2][h+3][0][0]!=crossing[2][h+3][1][0];
            for (int q = 0; q < (int)choices[g].size(); ++q) {
                auto pair = choices[g][q];
                root[g] = pair.first;
                array<const Box*,6> fixed{};fixed[g]=&base_boxes[pair.first].p;
                for (int i = 0; i < n; ++i) {
                    if (middle ? base_boxes[i].ext != 0 : base_boxes[i].ext != (opposite_sides ? -1 : 1)) continue;
                    if (!edge(g,pair.first,0,h+3,i,0) || !edge(g,pair.second,1,h+3,i,0)) continue;
                    fixed[h+3]=&base_boxes[i].p;
                    if (possible_tilts(fixed)) partner[h][g][i][q/64] |= uint64_t(1) << (q%64);
                }
            }
        }
        for (int i = 0; i < n; ++i)
            if (has_bit(partner[h][0][i]) && has_bit(partner[h][1][i])) singletons[h].push_back(i);
    }
    for (int i : singletons[0])
        for (int j : singletons[1]) {
            if (!edge(3,i,0,4,j,0)) continue;
            for (int k : singletons[2]) {
                if (!edge(3,i,0,5,k,0) || !edge(4,j,0,5,k,0) || !possible_triangle(3,i,4,j,5,k)) continue;
                array<vector<int>,2> selected;
                for (int g = 0; g < 2; ++g) {
                    for (int d = 0; d < (int)partner[0][g][i].size(); ++d) {
                        uint64_t mask = partner[0][g][i][d] & partner[1][g][j][d] & partner[2][g][k][d];
                        for (; mask; mask &= mask-1) {
                            int q = 64*d+__builtin_ctzll(mask), a = choices[g][q].first;
                            if (possible_triangle(g,a,3,i,4,j) && possible_triangle(g,a,3,i,5,k) && possible_triangle(g,a,4,j,5,k))
                                selected[g].push_back(q);
                        }
                    }
                    if (selected[g].empty()) break;
                }
                for (int left : selected[0])
                    for (int right : selected[1]) {
                        const auto &a = choices[0][left], &b = choices[1][right];
                        if (opposite_sides && base_boxes[a.first].ext == base_boxes[b.first].ext) continue;
                        root[0] = a.first;
                        root[1] = b.first;
                        if (!edge(0,a.first,0,1,b.first,0) || !edge(0,a.second,1,1,b.first,0)
                            || !edge(0,a.first,0,1,b.second,1) || !edge(0,a.second,1,1,b.second,1)) continue;
                        if (!possible_triangle(0,a.first,1,b.first,3,i) || !possible_triangle(0,a.first,1,b.first,4,j)
                            || !possible_triangle(0,a.first,1,b.first,5,k)) continue;
                        ++assignments;
                        if (refine({a.aligned_first,a.aligned_second,b.aligned_first,b.aligned_second,i,j,k})) return true;
                    }
            }
        }
    return false;
}

int compatible_signs(int i,int j){
    uint64_t key=(uint64_t(min(i,j))<<32)|unsigned(max(i,j));
    auto [it,new_key]=sign_cache.try_emplace(key);
    if(new_key){auto &a=refined_boxes[i],&b=refined_boxes[j];it->second=feasible_signs(a.p,b.p,a.s,b.s);}
    if(sign_cache.size()>4000000){int result=it->second;sign_cache.clear();return result;}
    return it->second;
}
bool survives_pair(array<int,4> selected){
    ++nodes;
    for(int q:selected)if(q<0)return false;
    int mask=3;
    for(int i:{0,1})for(int j:{2,3}){
        mask &= compatible_signs(selected[i],selected[j]);if(!mask)return false;
    }
    int own=-1,dim=-1,size=0;
    for(int i:{0,2}){
        auto &p=refined_boxes[selected[i]].p;
        array<Range,3> vars{p.a,p.b,p.f};
        for(int d=0;d<3;++d)if(vars[d].hi-vars[d].lo>size){own=i;dim=d;size=vars[d].hi-vars[d].lo;}
    }
    if(size<8)return true;
    for(bool way:{false,true}){
        auto child=selected;child[own]=child_box(selected[own],dim,way);
        child[own+1]=child_box(selected[own+1],dim,way);
        if(survives_pair(child))return true;
    }
    return false;
}
bool survives_exterior_pairs() {
    const auto &pairs = choices[0];
    for(size_t i=0;i<pairs.size();i++)
      for(size_t j=i;j<pairs.size();j++){
        auto p=pairs[i],q=pairs[j];
        if(!(pair_signs[p.first][q.first]&pair_signs[p.first][q.second]&pair_signs[p.second][q.first]&pair_signs[p.second][q.second]))continue;
        ++assignments;
        if(survives_pair({p.aligned_first,p.aligned_second,q.aligned_first,q.aligned_second})){return true;}
      }
    return false;
}

#ifndef CYLINDER_PAIRED_LIBRARY
int main(int argc, char** argv) {
    if (argc == 3 && string(argv[2]) == "--exterior") {
        band = atoi(argv[1]);
        if (band != 68 || !read_cover(146)) return 2;
        locked_homogeneous_pairs = true;
        refined_boxes = base_boxes;
        prepare_pairs();
        if (survives_exterior_pairs()) { cout << "unresolved" << endl; return 1; }
        cerr << choices[0].size() << " parallel pairs, " << assignments << " pair choices, " << nodes << " refinements";
        cout << "excluded" << endl;
        return 0;
    }
    bool one_wide = argc == 3 && string(argv[2]) == "--opposite-wide";
    bool both_normalized = argc == 3 && string(argv[2]) == "--opposite-normalized";
    opposite_sides = one_wide || both_normalized;
    if (!opposite_sides && argc != 2 && argc != 5) return 2;
    band = atoi(argv[1]);
    mixed_family = argc == 5 || one_wide;
    if (one_wide) {
        if (band < 80 || band > 86) return 2;
        flexible = (21175 ^ 21174) | (21175 ^ 4791) | (21175 ^ 4790);
        read_order("011333-000000213023101",21175);
        crossing[3][5][0][0] = crossing[5][3][0][0] = 0;
        derive_tilt_ratios();
        lock_first_phase = true;
    } else if (both_normalized) {
        if (band < 80 || band > 89) return 2;
        flexible = 4278 ^ 4279;
        read_order("001333-000000111223011",4278);
        locked_homogeneous_pairs = true;
    } else if (mixed_family) {
        string shape=argv[2];
        if (band<80 || band>86 || (shape!="012333-000002033213000" && shape!="012333-000002003123100"
             && shape!="012333-000002013023011" && shape!="012333-000002023213000"
             && shape!="012333-000002003123000")) return 2;
        flexible=stoull(argv[4]);
        read_order(shape, stoull(argv[3]));
        derive_tilt_ratios();
        lock_first_phase = true;
    } else {
        if (band<49 || band>75) return 2;
        locked_homogeneous_pairs = true;
        flexible = 227840 ^ 227328;
        read_order("001333-000000000223000",227840);
        crossing[3][4][0][0] = crossing[4][3][0][0] = 0;
    }
    if (!read_cover(mixed_family ? 131 : 146)) return 2;
    refined_boxes = base_boxes;
    prepare_pairs();
    index_directions();
    for (int m : {-1,1})
        for (int t : {-1,1}) {
            crossing_orientation = m;
            order_orientation = t;
            if (survives_sense()) { cout << "unresolved" << endl; return 1; }
        }
    cerr << choices[0].size() << " first pairs, " << choices[1].size() << " second pairs, " << assignments << " coarse assignments, " << nodes << " refinements";
    cout << "excluded" << endl;
}

#endif
