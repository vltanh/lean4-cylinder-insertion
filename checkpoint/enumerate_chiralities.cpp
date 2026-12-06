// Enumerate switching classes on nine vertices using their unique Eulerian graphs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <set>
#include <string>
#include <vector>

using Graph = std::uint64_t;

Graph edge(int i, int j) {
    if (i > j) std::swap(i, j);
    return Graph{1} << (j * (j - 1) / 2 + i);
}

// Order vertices by degree, then minimize the adjacency bits over all orders
// within each equal-degree group. This is an isomorphism invariant.
Graph canonical(Graph graph, int n) {
    std::array<int, 9> degree{};
    for (int j = 1; j < n; ++j)
        for (int i = 0; i < j; ++i)
            if (graph & edge(i, j)) { ++degree[i]; ++degree[j]; }

    std::vector<std::vector<int>> groups;
    for (int d = 0; d < n; ++d) {
        std::vector<int> group;
        for (int i = 0; i < n; ++i) if (degree[i] == d) group.push_back(i);
        if (!group.empty()) groups.push_back(group);
    }

    std::array<int, 9> order{};
    Graph best = std::numeric_limits<Graph>::max();
    auto visit = [&](auto&& self, std::size_t index, int start, Graph partial) -> void {
        if (index == groups.size()) { best = partial; return; }
        auto group = groups[index];
        do {
            Graph next = partial;
            for (int j = 0; j < static_cast<int>(group.size()); ++j) {
                int k = start + j;
                order[k] = group[j];
                for (int i = 0; i < k; ++i)
                    if (graph & edge(order[i], order[k])) next |= edge(i, k);
            }
            if (next < best)
                self(self, index + 1, start + static_cast<int>(group.size()), next);
        } while (std::next_permutation(group.begin(), group.end()));
    };
    visit(visit, 0, 0, 0);
    return best;
}

int main(int argc, char** argv) {
    const bool merge_mirrors = argc == 2 && std::string(argv[1]) == "--up-to-reflection";
    if (argc != 1 && !merge_mirrors) return 2;

    std::set<Graph> graphs{0};
    for (int n = 1; n < 8; ++n) {
        std::set<Graph> next;
        for (Graph graph : graphs)
            for (Graph mask = 0; mask < (Graph{1} << n); ++mask)
                next.insert(canonical(graph | (mask << (n*(n-1)/2)), n+1));
        graphs.swap(next);
    }

    std::set<Graph> classes;
    for (Graph graph : graphs) {
        Graph odd = 0;
        for (int j = 1; j < 8; ++j)
            for (int i = 0; i < j; ++i)
                if (graph & edge(i,j)) odd ^= (Graph{1} << i) | (Graph{1} << j);
        classes.insert(canonical(graph | (odd << 28), 9));
    }

    const Graph full = (Graph{1} << 36) - 1;
    std::set<Graph> representatives;
    std::size_t fixed = 0;
    for (Graph graph : classes) {
        Graph mirror = canonical(full ^ graph, 9);
        if (!classes.count(mirror)) return 1;
        if (graph == mirror) ++fixed;
        representatives.insert(std::min(graph, mirror));
    }
    if (classes.size() != 2038 || fixed != 10 || representatives.size() != 1024) return 1;
    std::cerr << classes.size() << " switching classes, " << fixed
              << " self-complementary, " << representatives.size() << " up to reflection.\n";
    for (Graph graph : (merge_mirrors ? representatives : classes)) std::cout << graph << '\n';
}
