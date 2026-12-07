// Joint clearance search for two homogeneous parallel pairs and three singletons.
#define CYLINDER_PAIRED_LIBRARY
#include "paired_order.cpp"

using PairBoxes = array<int,4>;
using AllBoxes = array<int,7>;

int straddled_count;

bool pairs_compatible(const PairBoxes& ids) {
    int signs = 3;
    for (int i : {0,1}) for (int j : {2,3}) {
        signs &= compatible_signs(ids[i],ids[j]);
        if (!signs) return false;
    }
    return true;
}

template <size_t N>
bool refine_placements(array<int,N> ids, int budget) {
    if constexpr (N == 7) ++nodes;
    if (any_of(ids.begin(),ids.end(),[](int i) { return i < 0; })) return false;
    if (!pairs_compatible({ids[0],ids[1],ids[2],ids[3]})) return false;
    for (size_t j=4; j<N; ++j) {
        for (int i : {0,2})
            if (!(compatible_signs(ids[i],ids[j]) & compatible_signs(ids[i+1],ids[j]))) return false;
        for (size_t k=4; k<j; ++k)
            if (!compatible_signs(ids[k],ids[j])) return false;
    }
    if (budget == 0) return true;
    int largest=0, owner=-1, dimension=-1;
    for (size_t i=0; i<N; ++i) {
        if (i==1 || i==3) continue;
        const auto& box=refined_boxes[ids[i]].p;
        array<Range,3> ranges{box.a,box.b,box.f};
        for (int d=0; d<3; ++d) {
            int width=ranges[d].hi-ranges[d].lo;
            if (width>largest) { largest=width; owner=i; dimension=d; }
        }
    }
    if (largest<8) return true;
    for (bool upper : {false,true}) {
        auto child=ids;
        child[owner]=child_box(ids[owner],dimension,upper);
        if (owner<4) child[owner+1]=child_box(ids[owner+1],dimension,upper);
        if (refine_placements(child,budget-1)) return true;
    }
    return false;
}

bool survives_layout() {
    const auto& pairs=choices[0];
    const int count=pairs.size(), words=(count+63)/64;
    vector<Bits> partners(base_boxes.size(),Bits(words)), pair_edges(count,Bits(words));
    for (int a=0; a<count; ++a) {
        const auto& p=pairs[a];
        for (int i=0; i<(int)base_boxes.size(); ++i)
            if (base_boxes[i].ext!=1 && (pair_signs[p.first][i] & pair_signs[p.second][i]))
                partners[i][a/64] |= uint64_t(1)<<(a%64);
        for (int b=a; b<count; ++b) {
            const auto& q=pairs[b];
            if (opposite_sides && base_boxes[p.first].ext==base_boxes[q.first].ext) continue;
            if (!(pair_signs[p.first][q.first] & pair_signs[p.first][q.second]
                  & pair_signs[p.second][q.first] & pair_signs[p.second][q.second])) continue;
            if (refine_placements(PairBoxes{p.aligned_first,p.aligned_second,q.aligned_first,q.aligned_second},band>=60?15:4))
                pair_edges[a][b/64] |= uint64_t(1)<<(b%64);
        }
    }
    vector<int> positive,negative,exterior;
    for (int i=0; i<(int)base_boxes.size(); ++i) {
        if (!has_bit(partners[i])) continue;
        auto& point=base_boxes[i];
        if (point.ext) exterior.push_back(i);
        else (point.s>0 ? positive : negative).push_back(i);
    }
    auto seconds=straddled_count==1?exterior:positive;
    if (straddled_count==2) seconds.insert(seconds.end(),negative.begin(),negative.end());
    for (int i : positive) for (int j : seconds) {
        if (!pair_signs[i][j] || (straddled_count>=2 && base_boxes[j].s>0 && i>j)) continue;
        auto thirds=exterior;
        if (straddled_count==3) {
            thirds=negative;
            for (int k : positive) if (k>=j) thirds.push_back(k);
        }
        for (int k : thirds) {
            if ((straddled_count==1 && j>k) || !pair_signs[i][k] || !pair_signs[j][k]) continue;
            Bits candidates(words);
            for (int d=0; d<words; ++d) candidates[d]=partners[i][d]&partners[j][d]&partners[k][d];
            for (int d=0; d<words; ++d) for (uint64_t mask=candidates[d]; mask; mask&=mask-1) {
                int a=64*d+__builtin_ctzll(mask);
                const auto& p=pairs[a];
                for (int e=d; e<words; ++e) for (uint64_t bs=candidates[e]&pair_edges[a][e]; bs; bs&=bs-1) {
                    const auto& q=pairs[64*e+__builtin_ctzll(bs)];
                    ++assignments;
                    if (refine_placements(AllBoxes{p.aligned_first,p.aligned_second,q.aligned_first,q.aligned_second,i,j,k},1000)) return true;
                }
            }
        }
    }
    return false;
}

// At a 2+3 exterior split, the two normalized pairs have opposite signs.
// Enumerate the two pairs first so that their common refinements can be reused.
bool survives_two_straddled() {
    const auto& pairs = choices[0];
    int count = base_boxes.size();
    int words = (count + 63) / 64;
    vector<Bits> partners(pairs.size(), Bits(words));
    for (size_t a = 0; a < pairs.size(); ++a) {
        const auto& p = pairs[a];
        for (int i = 0; i < count; ++i)
            if (base_boxes[i].ext != 1 && (pair_signs[p.first][i] & pair_signs[p.second][i]))
                partners[a][i/64] |= uint64_t(1) << (i%64);
    }
    size_t permanent = refined_boxes.size();
    for (size_t a = 0; a < pairs.size(); ++a) {
        for (size_t b = a; b < pairs.size(); ++b) {
            const auto &p = pairs[a], &q = pairs[b];
            if (base_boxes[p.first].ext == base_boxes[q.first].ext) continue;
            if (!(pair_signs[p.first][q.first] & pair_signs[p.first][q.second]
                  & pair_signs[p.second][q.first] & pair_signs[p.second][q.second])) continue;
            if (refined_boxes.size() > 65000 || sign_cache.size() > 600000) {
                refined_boxes.erase(refined_boxes.begin() + permanent, refined_boxes.end());
                child_cache.clear();
                sign_cache.clear();
            }
            PairBoxes four{p.aligned_first, p.aligned_second, q.aligned_first, q.aligned_second};
            if (!refine_placements(four, 14)) continue;
            array<int,5> five{four[0], four[1], four[2], four[3], 0};
            vector<int> positive, negative, exterior;
            for (int d = 0; d < words; ++d) {
                for (uint64_t bits = partners[a][d] & partners[b][d]; bits; bits &= bits - 1) {
                    int k = 64*d + __builtin_ctzll(bits);
                    five[4] = k;
                    if (!refine_placements(five, 8)) continue;
                    const auto &box = base_boxes[k];
                    if (box.ext) exterior.push_back(k);
                    else (box.s > 0 ? positive : negative).push_back(k);
                }
            }
            for (int k : exterior) {
                array<int,6> six{four[0], four[1], four[2], four[3], k, 0};
                auto compatible = [&](const vector<int>& candidates) {
                    vector<int> result;
                    for (int i : candidates) {
                        six[5] = i;
                        if (pair_signs[k][i] && refine_placements(six, 8))
                            result.push_back(i);
                    }
                    return result;
                };
                auto first = compatible(positive);
                if (first.empty()) continue;
                auto second = compatible(negative);
                for (int i : first) {
                    auto survives_with = [&](const vector<int>& others, bool ordered) {
                        for (int j : others) {
                            if ((ordered && j < i) || !pair_signs[i][j]) continue;
                            ++assignments;
                            if (refine_placements(AllBoxes{four[0],four[1],four[2],four[3],k,i,j}, 1000))
                                return true;
                        }
                        return false;
                    };
                    if (survives_with(first, true) || survives_with(second, false)) return true;
                }
            }
        }
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc!=3) return 2;
    band=atoi(argv[1]);
    straddled_count=abs(atoi(argv[2]));
    opposite_sides=atoi(argv[2])>0;
    if (straddled_count<1 || straddled_count>3 || !read_cover(opposite_sides?131:146)) return 2;
    locked_homogeneous_pairs=true;
    refined_boxes=base_boxes;
    prepare_pairs();
    bool survives = opposite_sides && straddled_count == 2 ? survives_two_straddled() : survives_layout();
    if (survives) { cout<<"unresolved"<<endl; return 1; }
    cerr<<choices[0].size()<<" pairs, "<<assignments<<" assignments, "<<nodes<<" refinements";
    cout<<"excluded"<<endl;
}
