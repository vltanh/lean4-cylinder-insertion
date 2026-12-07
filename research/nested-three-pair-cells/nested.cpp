// B straddles X and Y, X straddles Y. The last three entries are exterior to B.
#define CYLINDER_PAIRED_LIBRARY
#include "../straddled-outsiders/paired_order.cpp"

using Placement = array<int, 7>;
struct Endpoints { int positive, negative; };
int y_straddles, x_straddles, smaller_sign_count;
size_t coarse_tuples = 0;

int reverse_signs(int mask) { return ((mask & 1) << 1) | ((mask & 2) >> 1); }

bool possible_width(int group, int first, int second) {
    Range a = refined_boxes[first].p.f, b = refined_boxes[second].p.f;
    // In opposite branches the deviation from antipodal is |f1+f2|.
    const bool two_outsiders = group == 0 ? x_straddles == 0 : y_straddles == 2;
    int maximum = group == 1 || two_outsiders ? 600 : 28 * grid;
    return a.lo + b.lo <= maximum && a.hi + b.hi >= -maximum &&
           (!two_outsiders || a.lo + b.lo <= -6 * grid || a.hi + b.hi >= 6 * grid);
}

int sign_options(int first, int second, int singleton) {
    int a = compatible_signs(first, singleton), b = compatible_signs(second, singleton);
    return (a & b ? 1 : 0) | (a & reverse_signs(b) ? 2 : 0);
}

bool possible(const Placement &v, int length, int depth) {
    for (int i = 0; i < length; ++i) if (v[i] < 0) return false;
    if (!possible_width(0, v[0], v[1]) || !possible_width(1, v[2], v[3])) return false;
    if (Big(nearest(refined_boxes[v[0]].p.sb)) * 10000 >
        Big(magnitude(refined_boxes[v[2]].p.sb)) * 4845) return false;
    int mutual = 3;
    for (int y : {v[2], v[3]}) {
        mutual &= compatible_signs(v[0], y) & reverse_signs(compatible_signs(v[1], y));
    }
    if (!mutual) return false;
    int required_flips = 0, allowed_flips = 7 - length;
    for (int j = 4; j < length; ++j) {
        int state = sign_options(v[0], v[1], v[j]);
        if (!state) return false;
        required_flips += state == 2;
        allowed_flips += (state & 2) != 0;
        int y_state = j < 4 + y_straddles ? 2 : 1;
        if (!(sign_options(v[2], v[3], v[j]) & y_state)) return false;
        for (int k = 4; k < j; ++k) if (!compatible_signs(v[k], v[j])) return false;
    }
    if (required_flips > x_straddles || allowed_flips < x_straddles) return false;
    if (depth == 0) return true;
    int span = 0, owner = -1, dimension = -1;
    for (int i = 0; i < length; ++i) {
        const auto &p = refined_boxes[v[i]].p;
        array<Range, 3> coordinates{p.a, p.b, p.f};
        // An endpoint shares both direction coordinates with its mate.
        for (int d = (i == 1 || i == 3) ? 2 : 0; d < 3; ++d) {
            int width = coordinates[d].hi - coordinates[d].lo;
            if (width > span) { span = width; owner = i; dimension = d; }
        }
    }
    if (span < 8) return true;
    for (bool upper : {false, true}) {
        Placement child = v;
        child[owner] = child_box(v[owner], dimension, upper);
        if ((owner == 0 || owner == 2) && dimension < 2)
            child[owner+1] = child_box(v[owner+1], dimension, upper);
        if (possible(child, length, depth - 1)) return true;
    }
    return false;
}

void clear_subdivisions() {
    if (refined_boxes.size() <= 65000 && sign_cache.size() <= 500000) return;
    refined_boxes.erase(refined_boxes.begin() + base_boxes.size(), refined_boxes.end());
    child_cache.clear(); sign_cache.clear();
}

bool has_survivor() {
    const int n = base_boxes.size();
    array<vector<Endpoints>, 2> choices;
    vector<int> exterior;
    for (int i = 0; i < n; ++i) {
        const auto &a = base_boxes[i];
        if (a.ext) { exterior.push_back(i); continue; }
        if (a.s != 1) continue;
        for (int j = 0; j < n; ++j) {
            const auto &b = base_boxes[j];
            if (b.ext || b.s != -1 || a.p.a.lo != b.p.a.lo || a.p.a.hi != b.p.a.hi ||
                a.p.b.lo != b.p.b.lo || a.p.b.hi != b.p.b.hi) continue;
            for (int group : {0, 1}) if (possible_width(group, i, j)) choices[group].push_back({i, j});
        }
    }
    for (auto x : choices[0]) for (auto y : choices[1]) {
        clear_subdivisions();
        Placement v{x.positive, x.negative, y.positive, y.negative, -1, -1, -1};
        if (!possible(v, 4, 12)) continue;
        vector<int> flipped, constant;
        for (int i : exterior) {
            if (!smaller_sign_count && band < 76 && base_boxes[i].ext > 0) continue;
            int a = pair_signs[x.positive][i], b = pair_signs[x.negative][i];
            if (x_straddles == 0 ? !(a & b) : (!a || !b)) continue;
            a = pair_signs[y.positive][i]; b = pair_signs[y.negative][i];
            if (a & reverse_signs(b)) { v[4] = i; if (possible(v, 5, 7)) flipped.push_back(i); }
            if (y_straddles == 2 && (a & b)) constant.push_back(i);
        }
        const auto &third = y_straddles == 2 ? constant : flipped;
        for (size_t i = 0; i < flipped.size(); ++i) for (size_t j = i; j < flipped.size(); ++j) {
            v[4] = flipped[i]; v[5] = flipped[j];
            if (!pair_signs[v[4]][v[5]]) continue;
            clear_subdivisions();
            if (!possible(v, 6, 8)) continue;
            for (size_t k = y_straddles == 2 ? 0 : j; k < third.size(); ++k) {
                v[6] = third[k];
                int positive = (base_boxes[v[4]].ext > 0) + (base_boxes[v[5]].ext > 0) + (base_boxes[v[6]].ext > 0);
                if (min(positive, 3 - positive) != smaller_sign_count ||
                    !pair_signs[v[4]][v[6]] || !pair_signs[v[5]][v[6]]) continue;
                ++coarse_tuples;
                if (possible(v, 7, 1000)) return true;
            }
        }
    }
    return false;
}

int main(int argc, char **argv) {
    if (argc != 5) return 2;
    band = stoi(argv[1]); y_straddles = stoi(argv[2]); x_straddles = stoi(argv[3]); smaller_sign_count = stoi(argv[4]);
    if ((y_straddles != 2 && y_straddles != 3) || x_straddles < 0 || x_straddles > 1 ||
        smaller_sign_count < 0 || smaller_sign_count > 1 || band < (smaller_sign_count ? 76 : 49) || band >= 90 || !read_cover(146)) return 2;
    refined_boxes = base_boxes;
    if (has_survivor()) { cout << "unresolved\n"; return 1; }
    cout << "excluded\n"; cerr << coarse_tuples << " candidate triples";
}
