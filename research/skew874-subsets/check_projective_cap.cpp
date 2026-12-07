// Bearings use half-degree units. Every interval is closed and outward.
#include <algorithm>
#include <array>
#include <iostream>
#include <vector>

constexpr int vertices = 8;
constexpr int edges = 28;
constexpr int half = 360;
constexpr int turn = 720;
struct Interval { int lo, hi; };
struct Wedge { int first, second, shift; };
using Box = std::array<Interval, edges>;
using Placement = std::array<int, vertices>;
int index_of[vertices][vertices];

std::vector<Wedge> wedges(int mask) {
    std::vector<Wedge> result;
    auto add = [&](int at, int j, int k, bool positive) {
        if (!positive) std::swap(j, k);
        result.push_back({index_of[at][j], index_of[at][k],
                          (at > k ? half : 0) - (at > j ? half : 0)});
    };
    for (int i = 0; i < vertices; ++i)
        for (int j = i+1; j < vertices; ++j)
            for (int k = j+1; k < vertices; ++k) {
                bool positive = (((mask >> i) ^ (mask >> j) ^ (mask >> k)) & 1) == 0;
                add(i, j, k, positive);
                add(j, k, i, positive);
                add(k, i, j, positive);
            }
    return result;
}

Box initial(const Placement& position, int mask, int marked) {
    constexpr int aperture[] = {0,20,61,68,70};
    Box b{};
    for (int i = 0; i < vertices; ++i)
        for (int j = i+1; j < vertices; ++j) {
            int steps = (position[j] - position[i] + vertices) % vertices;
            int center = half + 45*(2*position[i] + steps);
            bool negative = i >= vertices-marked;
            if (negative ^ bool(((mask >> i) ^ (mask >> j)) & 1)) center += half;
            center %= turn;
            int error = 2*aperture[std::min(steps, vertices-steps)];
            b[index_of[i][j]] = {center-error, center+error};
        }
    return b;
}

bool possible(Box b, const std::vector<Wedge>& constraints) {
    bool changed;
    do {
        changed = false;
        for (auto w : constraints) {
            auto a = b[w.first], c = b[w.second];
            int low = c.lo-a.hi+w.shift, high = c.hi-a.lo+w.shift;
            int first = 10000, last = -10000;
            for (int lift = -2; lift <= 2; ++lift) {
                int l = std::max(low, lift*turn);
                int h = std::min(high, lift*turn+half);
                if (l <= h) { first = std::min(first,l); last = std::max(last,h); }
            }
            if (first > last) return false;
            auto& x = b[w.first];
            auto& y = b[w.second];
            x.lo = std::max(a.lo, c.lo+w.shift-last);
            x.hi = std::min(a.hi, c.hi+w.shift-first);
            y.lo = std::max(c.lo, a.lo-w.shift+first);
            y.hi = std::min(c.hi, a.hi-w.shift+last);
            if (x.lo > x.hi || y.lo > y.hi) return false;
            changed |= x.lo != a.lo || x.hi != a.hi || y.lo != c.lo || y.hi != c.hi;
        }
    } while (changed);
    return true;
}

int main() {
    int id = 0;
    for (int i = 0; i < vertices; ++i)
        for (int j = i+1; j < vertices; ++j) index_of[i][j] = index_of[j][i] = id++;
    // The one-negative-edge limiting family must survive on its actual foot order.
    Placement control{0,1,2,3,4,5,7,6};
    if (!possible(initial(control, 0, 2), wedges(0))) return 2;
    int assignments = 0;
    for (int mask = 0; mask < (1 << vertices); ++mask) {
        auto constraints = wedges(mask);
        Placement place{0,1,2,3,4,5,6,7};
        do {
            ++assignments;
            if (possible(initial(place, mask, 3), constraints)) {
                std::cerr << "Unresolved orientation and footprint placement.\n";
                return 1;
            }
        } while (std::next_permutation(place.begin()+1, place.end()));
    }
    if (assignments != 1290240) return 2;
    std::cout << "Excluded all " << assignments
              << " orientation and footprint assignments; positive control retained.\n";
}
