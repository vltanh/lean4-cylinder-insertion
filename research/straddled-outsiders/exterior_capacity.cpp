#include <map>
#define CYLINDER_OUTSIDER_GRAPH_LIBRARY
#include "six_outsiders.cpp"

int effective_width;
uint64_t tuples = 0, refinements = 0;
vector<Box> vertices;
vector<array<int,2>> children;
map<array<int,6>,int> vertex_ids;
unordered_map<uint64_t,bool> pair_cache;

bool in_exterior_domain(const Box &box) {
    int bearing = max({0, box.a.lo, -box.a.hi});
    int angle = effective_width + bearing;
    return box.sf.hi + cosine(angle, angle).hi >= chord_floor;
}

int vertex_id(const Box &box) {
    array<int,6> key{box.a.lo,box.a.hi,box.b.lo,box.b.hi,box.f.lo,box.f.hi};
    auto [it, fresh] = vertex_ids.try_emplace(key, int(vertices.size()));
    if (fresh) {
        vertices.push_back(box);
        children.push_back({-2,-2});
    }
    return it->second;
}

bool compatible_exterior(const Box &a, const Box &b) {
    return compatible_without_product(a,b,1,1) && !product_exclude(a,b,1,1);
}

bool adjacent(int a, int b) {
    uint64_t key = (uint64_t(min(a,b)) << 32) | uint64_t(max(a,b));
    auto [it, fresh] = pair_cache.try_emplace(key, false);
    if (fresh) it->second = compatible_exterior(vertices[a], vertices[b]);
    return it->second;
}

int diameter(const Box &p) {
    return max({p.a.hi-p.a.lo, p.b.hi-p.b.lo, p.f.hi-p.f.lo});
}

array<int,2> split_box(int index) {
    if (children[index][0] != -2) return children[index];
    auto p = vertices[index];
    array<Range,3> ranges{p.a,p.b,p.f};
    int axis = 0;
    for (int d = 1; d < 3; ++d)
        if (ranges[d].hi-ranges[d].lo > ranges[axis].hi-ranges[axis].lo) axis = d;
    const int lo = ranges[axis].lo, hi = ranges[axis].hi;
    int mid = lo + 4*((hi-lo)/8);
    if (mid <= lo || mid >= hi) abort();
    array<int,2> result;
    for (int side = 0; side < 2; ++side) {
        ranges[axis] = side ? Range{mid,hi} : Range{lo,mid};
        Box child(ranges[0],ranges[1],ranges[2]);
        result[side] = in_exterior_domain(child) ? vertex_id(child) : -1;
    }
    return children[index] = result;
}

bool survives(vector<int> ids) {
    ++refinements;
    int largest = 0;
    for (int id : ids) largest = max(largest, diameter(vertices[id]));
    if (largest < 8) return true;

    int chosen = -1;
    for (size_t i = 0; i < ids.size(); ++i) {
        int width = diameter(vertices[ids[i]]);
        if (width < 8 || 2*width < largest) continue;
        auto child = split_box(ids[i]);
        bool allowed[2] = {child[0] >= 0, child[1] >= 0};
        for (size_t j = 0; j < ids.size(); ++j) {
            if (j == i) continue;
            for (int side = 0; side < 2; ++side)
                if (allowed[side]) allowed[side] = adjacent(child[side], ids[j]);
        }
        if (!allowed[0] && !allowed[1]) return false;
        if (!allowed[0] || !allowed[1]) {
            ids[i] = child[allowed[0] ? 0 : 1];
            return survives(ids);
        }
        if (width == largest && chosen < 0) chosen = int(i);
    }
    if (chosen < 0) abort();
    auto options = children[ids[chosen]];
    for (int option : options) {
        ids[chosen] = option;
        if (survives(ids)) return true;
    }
    return false;
}

bool surviving_clique(const vector<Mask> &edges, Mask candidates,
                      int needed, vector<int> &tuple) {
    if (needed == 0) {
        ++tuples;
        if (pair_cache.size() > 5000000) pair_cache.clear();
        return survives(tuple);
    }
    for (size_t w = 0; w < candidates.size(); ++w) {
        for (Word bits = candidates[w]; bits; bits &= bits-1) {
            int vertex = int(vertex_in(w, bits));
            candidates[w] &= ~(Word(1) << (vertex%64));
            Mask next(candidates.size());
            for (size_t j = 0; j < next.size(); ++j) next[j] = candidates[j] & edges[vertex][j];
            tuple.push_back(vertex);
            if (surviving_clique(edges, next, needed-1, tuple)) return true;
            tuple.pop_back();
        }
    }
    return false;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    effective_width = atoi(argv[1]);
    int ticks;
    Z fixed;
    if (effective_width < 76*grid || effective_width > 104*grid ||
        !(cin >> ticks >> fixed) || ticks != grid || fixed != scale) return 2;
    for (int i = 0; i <= half; ++i) {
        Z low, high;
        if (!(cin >> low >> high) || low < 0 || low > high || high > scale) return 2;
        sine_table.push_back({low,high});
    }
    int count, required;
    if (!(cin >> count >> required) || count <= 0 || count > 30000 ||
        required < 2 || required > 7) return 2;
    for (int i = 0; i < count; ++i) {
        int a,b,c,d,e,f;
        if (!(cin >> a >> b >> c >> d >> e >> f)) return 2;
        if (a < -40*grid || a > b || b > 40*grid || c < 0 || c > d ||
            d > 180*grid || e < 25*grid || e > f || f > 155*grid) return 2;
        for (int x : {a,b,c,d,e,f}) if (x % 4 != 0) return 2;
        if (b-a + f-e >= 44*grid) return 2;
        Box box({a,b},{c,d},{e,f});
        if (in_exterior_domain(box)) vertex_id(box);
    }

    int n = int(vertices.size());
    vector<Mask> edges(n, Mask((n+63)/64));
    Mask all((n+63)/64);
    for (int i = 0; i < n; ++i) {
        connect(all,i);
        for (int j = 0; j < i; ++j) {
            if (compatible_exterior(vertices[i],vertices[j])) {
                connect(edges[i],j);
                connect(edges[j],i);
            }
        }
    }
    vector<int> tuple;
    bool kept = surviving_clique(edges, all, required, tuple);
    cerr << tuples << " coarse tuples, " << refinements << " refinement nodes\n";
    cout << (kept ? "unresolved" : "excluded") << "\n";
    return kept ? 1 : 0;
}
