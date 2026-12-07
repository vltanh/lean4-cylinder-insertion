#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using Integer = std::int64_t;
struct Range { Integer low, high; };
struct Ray { Range x, y; };
constexpr int phases = 240;
using Bits = std::bitset<phases>;
using Domains = std::array<Bits, 9>;
using Graph = std::array<std::array<Bits, phases>, 9>;

Range neg(Range a) { return {-a.high, -a.low}; }
Range add(Range a, Range b) { return {a.low+b.low, a.high+b.high}; }
Range product(Range a, Range b) {
    std::array<Integer,4> p = {a.low*b.low, a.low*b.high, a.high*b.low, a.high*b.high};
    auto bounds = std::minmax_element(p.begin(), p.end());
    return {*bounds.first, *bounds.second};
}
Ray read_ray(Integer scale) {
    Ray r;
    if (!(std::cin >> r.x.low >> r.x.high >> r.y.low >> r.y.high))
        throw std::runtime_error("Missing interval");
    for (auto z : {r.x,r.y})
        if (z.low < -scale || z.high > scale || z.low > z.high)
            throw std::runtime_error("Invalid interval");
    return r;
}

bool has_clique(const Graph& graph, const Domains& domains, int used,
                std::uint64_t& nodes) {
    ++nodes;
    if (used == 511) return true;
    int next = -1;
    for (int i=0; i<9; ++i) {
        if ((used & (1 << i)) == 0 &&
            (next < 0 || domains[i].count() < domains[next].count())) next = i;
    }
    for (int phase=0; phase<phases; ++phase) {
        if (!domains[next].test(phase)) continue;
        Domains reduced = domains;
        bool possible = true;
        for (int j=0; j<9; ++j) {
            if (j == next || (used & (1 << j))) continue;
            reduced[j] &= graph[(j-next+9)%9][phase];
            if (reduced[j].none()) { possible = false; break; }
        }
        if (possible && has_clique(graph, reduced, used | (1 << next), nodes))
            return true;
    }
    return false;
}

int main() {
    Integer m, slabs, scale, num, den;
    if (!(std::cin >> m >> slabs >> scale >> num >> den) || m != phases ||
        slabs <= 0 || scale != 1000000 || num <= 0 || den <= 0 || num >= den)
        throw std::runtime_error("Invalid grid");
    std::array<Ray, phases> center;
    for (auto& z : center) z = read_ray(scale);
    std::uint64_t nodes = 0;
    for (int slab=0; slab<slabs; ++slab) {
        std::array<Ray, 4> coefficients;
        for (auto& z : coefficients) z = read_ray(scale);
        Graph graph{};
        for (int r=1; r<=8; ++r) {
            const Ray ab = coefficients[std::min(r,9-r)-1];
            for (int i=0; i<phases; ++i) for (int j=0; j<phases; ++j) {
                Range diff = add(center[i].x, neg(center[j].x));
                if (r > 4) diff = neg(diff);
                const Range total = add(product(ab.x,diff),
                                        product(ab.y,add(center[i].y,center[j].y)));
                const Integer bound = std::max(-total.low,total.high);
                using Wide = __int128;
                const Wide left = Wide(7)*m*den*bound + Wide(44)*den*scale*scale;
                const Wide right = Wide(7)*m*num*scale*scale;
                if (left >= right) graph[r][i].set(j);
            }
        }
        for (int p=0; p<phases/2; ++p) {
            Domains domains{};
            domains[0].set(p);
            for (int j=1; j<9; ++j) for (int q=0; q<phases; ++q)
                if (q%(phases/2) >= p && graph[j][p].test(q)) domains[j].set(q);
            if (has_clique(graph, domains, 1, nodes)) {
                std::cerr << "Unresolved inclination slab " << slab << '\n';
                return 1;
            }
        }
    }
    std::cout << "Excluded all " << slabs << " inclination slabs at " << num
              << "/" << den << " in " << nodes << " search nodes.\n";
}
