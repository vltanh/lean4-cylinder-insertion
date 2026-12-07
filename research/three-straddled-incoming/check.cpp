// Three singleton outsiders between the pivot feet, with one incoming and one homogeneous pair.
#define CYLINDER_PAIRED_LIBRARY
#include "../straddled-outsiders/paired_order.cpp"

using Placement = array<int, 7>;

bool refines(const Placement &v, int size, int budget) {
    if (size == 7) ++nodes;
    for (int i = 0; i < size; ++i)
        if (v[i] < 0) return false;
    // A0,A1 are normalized. B0,B1 have shared direction and independent phases.
    if (!mixed_width(1, refined_boxes[v[2]].p, refined_boxes[v[3]].p)) return false;
    int common = 3;
    for (int i : {0,1})
        for (int j : {2,3}) {
            common &= compatible_signs(v[i],v[j]);
            if (!common) return false;
        }
    for (int j = 4; j < size; ++j) {
        if (!(compatible_signs(v[0],v[j]) & compatible_signs(v[1],v[j]))) return false;
        if (!compatible_signs(v[2],v[j]) || !compatible_signs(v[3],v[j])) return false;
        for (int k = 4; k < j; ++k)
            if (!compatible_signs(v[k],v[j])) return false;
    }
    if (budget == 0) return true;
    int width = 0, owner = -1, dim = -1;
    for (int i = 0; i < size; ++i) {
        if (i == 1) continue;
        const auto &p = refined_boxes[v[i]].p;
        array<Range,3> bounds{p.a,p.b,p.f};
        for (int d = i == 3 ? 2 : 0; d < 3; ++d) {
            int span = bounds[d].hi - bounds[d].lo;
            if (span > width) { width = span; owner = i; dim = d; }
        }
    }
    if (width < 8) return true;
    for (bool upper : {false,true}) {
        auto child = v;
        child[owner] = child_box(v[owner],dim,upper);
        if (owner == 0 || (owner == 2 && dim < 2))
            child[owner+1] = child_box(v[owner+1],dim,upper);
        if (refines(child,size,budget-1)) return true;
    }
    return false;
}

bool survives() {
    vector<vector<int>> candidates(choices[0].size());
    for (size_t a = 0; a < choices[0].size(); ++a) {
        const auto &p = choices[0][a];
        for (int j = 0; j < (int)base_boxes.size(); ++j)
            if (base_boxes[j].ext == 0 && (pair_signs[p.first][j] & pair_signs[p.second][j]))
                candidates[a].push_back(j);
    }
    auto permanent = refined_boxes.size();
    for (size_t a = 0; a < choices[0].size(); ++a) {
        const auto &p = choices[0][a];
        for (const auto &q : choices[1]) {
            // Name the negative endpoint of B first.
            if (base_boxes[q.first].ext != -1) continue;
            if (!(pair_signs[p.first][q.first] & pair_signs[p.second][q.first]
                  & pair_signs[p.first][q.second] & pair_signs[p.second][q.second])) continue;
            if (refined_boxes.size() > 65000 || sign_cache.size() > 600000) {
                refined_boxes.erase(refined_boxes.begin() + permanent, refined_boxes.end());
                child_cache.clear();
                sign_cache.clear();
            }
            Placement v{p.aligned_first,p.aligned_second,q.first,q.second,0,0,0};
            if (!refines(v,4,16)) continue;
            vector<int> positive, negative;
            for (int x : candidates[a]) {
                v[4] = x;
                if (pair_signs[q.first][x] && pair_signs[q.second][x] && refines(v,5,8))
                    (base_boxes[x].s > 0 ? positive : negative).push_back(x);
            }
            for (int x : positive) {
                v[4] = x;
                for (int y : positive) {
                    if (y < x || !pair_signs[x][y]) continue;
                    v[5] = y;
                    if (!refines(v,6,10)) continue;
                    auto complete = [&](const vector<int> &remaining, bool ordered) {
                        for (int z : remaining) {
                            if ((ordered && z < y) || !pair_signs[x][z] || !pair_signs[y][z]) continue;
                            v[6] = z;
                            ++assignments;
                            if (refines(v,7,1000)) return true;
                        }
                        return false;
                    };
                    if (complete(positive,true) || complete(negative,false)) return true;
                }
            }
        }
    }
    return false;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    band = atoi(argv[1]);
    if (band < 76 || band > 86) return 2;
    opposite_sides = false;
    mixed_family = true;
    lock_first_phase = true;
    if (!read_cover(131)) return 2;
    refined_boxes = base_boxes;
    prepare_pairs();
    if (survives()) { cout << "unresolved" << endl; return 1; }
    cout << "excluded" << endl;
    cerr << assignments << " complete tuples, " << nodes << " refinement nodes";
}
