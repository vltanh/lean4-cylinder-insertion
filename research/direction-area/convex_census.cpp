#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>

constexpr int rim_mask = (1 << 9) - 1;
using Graph = std::uint64_t;

// Bits i mark rim edges (i,i+1). Shortcut bit i marks (i-1,i+1).
int count_switches(int rim, int shortcuts) {
    std::array<bool, 256> forbidden{};
    // Use the first eight rim edge changes as the vertex-switch identifier.
    // The ninth must make the total parity even.
    int common = __builtin_parity(unsigned(rim)) ? rim_mask : 0;
    forbidden[(rim ^ common) & 255] = true;
    for (int omitted = 0; omitted < 9; ++omitted) {
        int left = 1 << ((omitted + 8) % 9);
        int right = 1 << omitted;
        int keep = rim_mask ^ (left | right);
        int shortcut = (shortcuts >> omitted) & 1;
        if (__builtin_parity(unsigned(rim & keep)) != shortcut) continue;
        for (int target : {0, rim_mask}) {
            int changes = (rim ^ target) & keep;
            if (__builtin_parity(unsigned(changes))) changes |= left;
            forbidden[changes & 255] = true;
            forbidden[(changes ^ left ^ right) & 255] = true;
        }
    }
    return std::count(forbidden.begin(), forbidden.end(), true);
}

// Independently apply vertex switches and inspect all ten polygon boundaries.
int direct_count(int rim, int shortcuts) {
    int count = 0;
    for (int vertex_switch = 0; vertex_switch < 256; ++vertex_switch) {
        auto sw = [=](int i) { return (vertex_switch >> (i % 9)) & 1; };
        int switched_rim = rim;
        for (int i = 0; i < 9; ++i) switched_rim ^= (sw(i) ^ sw(i + 1)) << i;
        bool forbidden = (switched_rim == 0 || switched_rim == rim_mask);
        for (int k = 0; k < 9 && !forbidden; ++k) {
            int left = (k + 8) % 9;
            int keep = rim_mask ^ ((1 << left) | (1 << k));
            int sign = ((shortcuts >> k) & 1) ^ sw(left) ^ sw(k + 1);
            forbidden = (switched_rim & keep) == (sign ? keep : 0);
        }
        count += forbidden;
    }
    return count;
}

Graph edge(int a, int b) {
    if (a > b) std::swap(a, b);
    return Graph{1} << (b * (b - 1) / 2 + a);
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    std::ifstream input(argv[1]);
    if (!input) return 2;
    static int lookup[512][512];
    for (int r = 0; r < 512; ++r) {
        for (int s = 0; s < 512; ++s) {
            lookup[r][s] = count_switches(r, s);
            if (lookup[r][s] != direct_count(r, s)) return 1;
        }
    }
    std::vector<std::array<Graph, 18>> orders;
    std::array<int, 9> p{0, 1, 2, 3, 4, 5, 6, 7, 8};
    do {
        if (p[1] > p[8]) continue;
        std::array<Graph, 18> edges;
        for (int k = 0; k < 9; ++k) {
            edges[k] = edge(p[k], p[(k + 1) % 9]);
            edges[9 + k] = edge(p[(k + 8) % 9], p[(k + 1) % 9]);
        }
        orders.push_back(edges);
    } while (std::next_permutation(p.begin() + 1, p.end()));

    std::cout << "id,excluded_labeled_convex_orders,total_labeled_convex_orders\n";
    int id = 0;
    Graph graph;
    while (input >> graph) {
        int total = 0;
        for (const auto& order : orders) {
            int rim = 0, shortcuts = 0;
            for (int k = 0; k < 9; ++k) {
                if (graph & order[k]) rim |= 1 << k;
                if (graph & order[9 + k]) shortcuts |= 1 << k;
            }
            total += lookup[rim][shortcuts];
        }
        std::cout << id++ << ',' << total << ',' << orders.size() * 256 << '\n';
    }
    return id == 1024 && orders.size() == 20160 ? 0 : 1;
}
