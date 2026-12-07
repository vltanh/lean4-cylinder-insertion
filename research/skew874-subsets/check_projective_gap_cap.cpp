// Bearings use half-degree units. Every interval is closed and outward.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
namespace trig {
#include "../cyclic-doublets/face_geometry.hpp"
// The shared face header also declares a tetrahedral edge index.
int edge_slot(int i,int j) {return i==3?j:j==3?2:j==(i+1)%3?1:0;}
}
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
    constexpr int aperture[] = {0,30,64,71,73};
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

constexpr int gap_floor = 44370, gap_step = 1008, gap_count = 5;  // Millidegrees.
int rounded_down(int a, int b) { return a/b - (a%b < 0); }
int rounded_up(int a, int b) { return a/b + (a%b > 0); }
int radius_for_chord(int central) {
    // cos(phi) >= delta / chord. A larger chord upper bound gives an outer radius.
    int u = std::min(trig::half/2, rounded_up(central*trig::unit,2000));
    int chord = 2*trig::at_cos[trig::half/2-u].hi;
    if (chord <= 755300) return 0;
    int lower = int(int64_t(755300)*trig::scale/chord);
    return trig::radius[trig::scale+lower];
}

Box refined(const Placement& pos, const Placement& cells, int switches, int marked=3) {
    std::array<int,9> prefix_lo{}, prefix_hi{}, angle_lo{}, angle_hi{};
    for (int i=0; i<vertices; ++i) {
        prefix_lo[i+1] = prefix_lo[i] + gap_floor + gap_step*cells[i];
        prefix_hi[i+1] = prefix_hi[i] + gap_floor + gap_step*(cells[i]+1);
    }
    for (int i=0; i<=vertices; ++i) {
        angle_lo[i] = std::max(prefix_lo[i], 360000-(prefix_hi[8]-prefix_hi[i]));
        angle_hi[i] = std::min(prefix_hi[i], 360000-(prefix_lo[8]-prefix_lo[i]));
    }
    Box b;
    for (int i=0; i<vertices; ++i)
        for (int j=i+1; j<vertices; ++j) {
            int a=pos[i], c=pos[j], lo=std::min(a,c), hi=std::max(a,c);
            int upper = std::min(prefix_hi[hi]-prefix_hi[lo],
                                 360000-(prefix_lo[8]-prefix_lo[hi]+prefix_lo[lo]));
            int lower = std::max(prefix_lo[hi]-prefix_lo[lo],
                                 360000-(prefix_hi[8]-prefix_hi[hi]+prefix_hi[lo]));
            int central = upper<=180000 ? upper : (lower>180000 ? 360000-lower : 180000);
            int error = radius_for_chord(central);
            bool negative = bool(i>=vertices-marked) ^ bool(((switches>>i)^(switches>>j))&1);
            int offset = 360000 + (c<a ? 360000 : 0) + (negative ? 360000 : 0);
            int l = offset + angle_lo[a]+angle_lo[c];
            int h = offset + angle_hi[a]+angle_hi[c];
            int shift = 720000*((l+h)/1440000);
            b[index_of[i][j]] = {rounded_down(64*(l-shift)-2000*error,64000),
                                 rounded_up(64*(h-shift)+2000*error,64000)};
        }
    return b;
}

int gap_checks=0;
bool any_gap(const Placement& pos, int sw, const std::vector<Wedge>& constraints,
             Placement& cells, int i, int free_cells) {
    if (i==vertices) {
        ++gap_checks;
        return possible(refined(pos,cells,sw),constraints);
    }
    for (int k=0; k<=free_cells; ++k) {
        cells[i]=k;
        if (any_gap(pos,sw,constraints,cells,i+1,free_cells-k)) return true;
    }
    return false;
}

int main() {
    trig::init_tables();
    int id = 0;
    for (int i = 0; i < vertices; ++i)
        for (int j = i+1; j < vertices; ++j) index_of[i][j] = index_of[j][i] = id++;
    // The one-negative-edge limiting family must survive on its actual foot order.
    Placement control{0,1,2,3,4,5,7,6};
    if (!possible(initial(control, 0, 2), wedges(0)) ||
        !possible(refined(control,Placement{},0,2), wedges(0))) return 2;
    int assignments = 0;
    for (int mask = 0; mask < (1 << vertices); ++mask) {
        auto constraints = wedges(mask);
        Placement place{0,1,2,3,4,5,6,7};
        do {
            ++assignments;
            Placement cells{};
            if (possible(initial(place, mask, 3), constraints) && any_gap(place,mask,constraints,cells,0,gap_count)) {
                std::cerr << "Unresolved orientation and footprint placement.\n";
                return 1;
            }
        } while (std::next_permutation(place.begin()+1, place.end()));
    }
    if (assignments != 1290240) return 2;
    std::cout << "Excluded all " << assignments
              << " assignments and " << gap_checks << " refined gap cells; positive control retained.\n";
}
