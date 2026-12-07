#define CYLINDER_OUTSIDER_GRAPH_LIBRARY
#include "six_outsiders.cpp"

int next_vertex(const Mask &mask) {
    for (size_t word = 0; word < mask.size(); ++word)
        if (mask[word]) return int(vertex_in(word, mask[word]));
    return -1;
}

void remove_vertex(Mask &mask, int vertex) {
    mask[vertex/64] &= ~(Word(1) << (vertex%64));
}

bool contains_clique(const vector<Mask> &edges, Mask candidates, int required) {
    if (required == 1) return next_vertex(candidates) >= 0;

    // Color each remaining vertex. A clique uses at most one vertex of each color.
    Mask uncolored = candidates;
    vector<int> ordered, colors;
    for (int color = 1; next_vertex(uncolored) >= 0; ++color) {
        Mask available = uncolored;
        for (int v = next_vertex(available); v >= 0; v = next_vertex(available)) {
            ordered.push_back(v);
            colors.push_back(color);
            remove_vertex(uncolored, v);
            remove_vertex(available, v);
            for (size_t k = 0; k < available.size(); ++k) available[k] &= ~edges[v][k];
        }
    }
    // Candidates at index i or earlier have at most colors[i] colors.
    for (int i = int(ordered.size())-1; i >= 0; --i) {
        if (colors[i] < required) return false;
        int v = ordered[i];
        Mask smaller = candidates;
        for (size_t k = 0; k < smaller.size(); ++k) smaller[k] &= edges[v][k];
        if (contains_clique(edges, smaller, required-1)) return true;
        remove_vertex(candidates, v);
    }
    return false;
}

int main() {
    int angular_grid;
    Z fixed_scale;
    if (!(cin >> angular_grid >> fixed_scale) || angular_grid != grid || fixed_scale != scale)
        return 2;
    for (int i = 0; i <= half; ++i) {
        Z low, high;
        if (!(cin >> low >> high) || low > high || low < 0 || high > scale) return 2;
        sine_table.push_back({low, high});
    }
    int count, required;
    if (!(cin >> count >> required) || count < 1 || count > 30000 || required < 2 || required > 7)
        return 2;
    vector<Box> boxes;
    for (int i = 0; i < count; ++i) {
        int a, b, c, d, e, f;
        if (!(cin >> a >> b >> c >> d >> e >> f)) return 2;
        if (a > b || c > d || e > f || a < -40*grid || b > 40*grid ||
            c < 0 || d > 180*grid || e < 25*grid || f > 155*grid)
            return 2;
        for (int value : {a, b, c, d, e, f}) if (value % 4 != 0) return 2;
        // The transport bound rules out two occupants of any one vertex.
        if (b-a + f-e >= 44*grid) return 2;
        boxes.emplace_back(Range{a,b}, Range{c,d}, Range{e,f});
    }
    const int words = (count + 63)/64;
    vector<Mask> edges(count, Mask(words));
    Mask candidates(words);
    for (int i = 0; i < count; ++i) {
        connect(candidates, i);
        for (int j = i+1; j < count; ++j)
            if (compatible_without_product(boxes[i], boxes[j], 1, 1)) {
                connect(edges[i], j);
                connect(edges[j], i);
            }
    }
    bool kept = contains_clique(edges, candidates, required);
    cout << count << " boxes, " << required << " outsiders, "
         << (kept ? "unresolved" : "excluded") << "\n";
    return kept ? 1 : 0;
}
