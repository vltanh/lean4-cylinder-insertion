// Read the masks emitted by checkpoint/enumerate_chiralities.cpp --up-to-reflection.
// Print one CSV row per class, with all subset counts and the matching edit distance.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>

using Mask = std::uint64_t;
using Rows = std::array<unsigned, 9>;
constexpr unsigned FULL = (1U << 9) - 1;

Mask edge(int i, int j) {
    if (i > j) std::swap(i, j);
    return Mask{1} << (j * (j - 1) / 2 + i);
}

bool threshold(const Rows& neighbors, unsigned vertices) {
    while (vertices) {
        unsigned remaining = vertices;
        while (remaining) {
            int i = __builtin_ctz(remaining);
            remaining &= remaining - 1;
            unsigned others = vertices ^ (1U << i);
            unsigned adjacent = others & neighbors[i];
            if (adjacent == 0 || adjacent == others) {
                vertices = others;
                break;
            }
            if (remaining == 0) return false;
        }
    }
    return true;
}

std::array<Rows, 9> isolated_roots(Mask graph) {
    std::array<Rows, 9> result{};
    for (int r = 0; r < 9; ++r) {
        for (int j = 1; j < 9; ++j) {
            for (int i = 0; i < j; ++i) {
                if (r == i || r == j) continue;
                bool ij = graph & edge(i, j);
                bool ir = graph & edge(i, r);
                bool jr = graph & edge(j, r);
                if (ij ^ ir ^ jr) {
                    result[r][i] |= 1U << j;
                    result[r][j] |= 1U << i;
                }
            }
        }
    }
    return result;
}

bool feasible(const std::array<Rows, 9>& roots, unsigned subset) {
    for (int r = 0; r < 9; ++r)
        if ((subset & (1U << r)) && threshold(roots[r], subset ^ (1U << r)))
            return true;
    return false;
}

void matching_edits(unsigned vertices, Mask changes, std::vector<Mask>& result) {
    if (vertices == 0) {
        result.push_back(changes);
        return;
    }
    int i = __builtin_ctz(vertices);
    vertices ^= 1U << i;
    matching_edits(vertices, changes, result);
    for (int j = i + 1; j < 9; ++j)
        if (vertices & (1U << j))
            matching_edits(vertices ^ (1U << j), changes | edge(i, j), result);
}

int main() {
    std::vector<Mask> edits;
    matching_edits(FULL, 0, edits);
    if (edits.size() != 2620) return 1;
    std::sort(edits.begin(), edits.end(), [](Mask a, Mask b) {
        return __builtin_popcountll(a) < __builtin_popcountll(b);
    });
    std::cout << "label,size5,size6,size7,size8,size9,matching_edits\n";
    int label = 0;
    std::array<int, 10> largest{}, matching{};
    Mask graph;
    while (std::cin >> graph) {
        auto roots = isolated_roots(graph);
        std::array<int, 10> count{};
        for (unsigned subset = 0; subset <= FULL; ++subset) {
            int size = __builtin_popcount(subset);
            if (size >= 5 && feasible(roots, subset)) ++count[size];
        }
        int largest_size = 9;
        while (largest_size >= 5 && count[largest_size] == 0) --largest_size;
        ++largest[largest_size];
        int needed = -1;
        for (Mask change : edits) {
            if (feasible(isolated_roots(graph ^ change), FULL)) {
                needed = __builtin_popcountll(change);
                break;
            }
        }
        ++matching[needed + 1];
        std::cout << label++;
        for (int k = 5; k <= 9; ++k) std::cout << ',' << count[k];
        std::cout << ',' << needed << '\n';
    }
    return label == 1024 &&
           largest == std::array<int, 10>{0,0,0,0,0,1,122,613,252,36} &&
           matching == std::array<int, 10>{260,36,114,228,261,125,0,0,0,0} ? 0 : 1;
}
