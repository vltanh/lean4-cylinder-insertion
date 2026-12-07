// Closed rational interval proof for a regular orbit of five tangent axes.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>

using Integer = std::int64_t;
constexpr Integer scale = 1LL << 23;
constexpr int grid = 1 << 16;
constexpr Integer clearance_num = 7653;
constexpr Integer clearance_den = 10000;
// Each of the five frames can be independently rotated by operator norm <= 3/1000.
constexpr Integer error_numerator = 3, error_denominator = 1000;

struct Interval {
    Integer lo, hi;
    Interval operator+(Interval other) const { return {lo + other.lo, hi + other.hi}; }
    Interval operator-(Interval other) const { return {lo - other.hi, hi - other.lo}; }
    Interval operator-() const { return {-hi, -lo}; }
    Interval operator*(Interval other) const {
        auto products = {lo * other.lo, lo * other.hi, hi * other.lo, hi * other.hi};
        // Division truncates toward zero. The padding rounds out in both signs.
        return {(*std::min_element(products.begin(), products.end()) - scale + 1) / scale,
                (*std::max_element(products.begin(), products.end()) + scale - 1) / scale};
    }
    Integer abs_min() const { return std::max({Integer(0), lo, -hi}); }
    Integer abs_max() const { return std::max(hi, -lo); }
};

Interval enclose(Integer numerator, Integer denominator) {
    if (numerator < 0 || denominator <= 0) std::abort();
    return {scale * numerator / denominator, (scale * numerator + denominator - 1) / denominator};
}

const Interval one{scale, scale}, zero{0, 0};
constexpr Integer reduced_num = clearance_num - error_numerator * (clearance_den / error_denominator);
static_assert(clearance_den % error_denominator == 0);
const Interval chord_threshold = enclose(reduced_num * reduced_num, clearance_den * clearance_den);
const Integer one_frame_error = enclose(3*error_numerator, error_denominator).hi;
const Integer two_frame_error = enclose(6*error_numerator, error_denominator).hi;

struct Trig { Interval sin, cos; };
using Range = std::array<int, 2>;
using Box = std::array<Range, 5>;
std::array<Trig, grid + 1> endpoint;
std::array<Trig, 5> rotations;

Integer sq(Integer value) { return value * value; }

void initialize() {
    for (Integer k = 0; k <= grid; ++k) {
        Integer denominator = sq(grid) + sq(k);
        endpoint[k] = {enclose(2 * k * grid, denominator), enclose(sq(grid) - sq(k), denominator)};
    }
    // cos(72°) = (sqrt(5)-1)/4 and cos(36°) = cos(72°)+1/2.
    constexpr Integer unit = 100000000, c = 30901699;
    if (!(sq(4*c + unit) < 5*sq(unit) && 5*sq(unit) < sq(4*(c+1) + unit))) std::abort();
    auto first_quadrant = [](Integer cos_lo, Integer sin_lo, Integer sin_hi) {
        constexpr Integer unit = 100000000;
        if (!(sq(cos_lo+1) + sq(sin_lo) < sq(unit) &&
              sq(cos_lo) + sq(sin_hi) > sq(unit))) std::abort();
        return Trig{{enclose(sin_lo, unit).lo, enclose(sin_hi, unit).hi},
                    {enclose(cos_lo, unit).lo, enclose(cos_lo+1, unit).hi}};
    };
    auto acute72 = first_quadrant(c, 95105600, 95105700);
    auto acute36 = first_quadrant(c + unit/2, 58778500, 58778600);
    rotations = {Trig{zero, one}, acute72, Trig{acute36.sin, -acute36.cos},
                 Trig{-acute36.sin, -acute36.cos}, Trig{-acute72.sin, acute72.cos}};
}

Trig arc(Range r) {
    return {{endpoint[r[0]].sin.lo, endpoint[r[1]].sin.hi},
            {endpoint[r[1]].cos.lo, endpoint[r[0]].cos.hi}};
}

Trig quadrant(Trig t, int k) {
    switch(k) {
        case 0: return t;
        case 1: return {t.cos, -t.sin};
        case 2: return {-t.sin, -t.cos};
        default: return {-t.cos, t.sin};
    }
}

// Compare an upper bound for the padded reciprocal product to a lower
// bound for the norm of the cross product times the required clearance.
bool incompatible(Integer padded, Integer first, Integer second) {
    return static_cast<__int128>(padded)*padded*clearance_den*clearance_den <
           (static_cast<__int128>(first)*first + static_cast<__int128>(second)*second)
               * clearance_num*clearance_num;
}

bool exclude(const Box& box, int quadrant_f) {
    auto a = arc(box[0]), c = arc(box[1]), b = arc(box[2]);
    auto f = quadrant(arc(box[3]), quadrant_f), phi = arc(box[4]);
    auto delta = one - rotations[1].cos;
    auto orbit_product = c.sin*a.cos*a.sin*delta;
    auto orbit_v = (a.cos*rotations[1].sin).abs_min();
    auto orbit_w = (a.sin*a.cos*delta).abs_min();
    if (incompatible(2*orbit_product.abs_max() + two_frame_error, orbit_v, orbit_w))
        return true;
    if ((b.cos * f.cos).hi * 25 < -19 * scale) return true;

    // Coefficients of the reciprocal product and of the foot dot product.
    auto x = c.sin*a.sin*b.cos + f.sin*b.sin*a.cos;
    auto y = c.cos*b.cos - f.cos*a.cos;
    auto z = c.sin*a.cos*b.sin + f.sin*b.cos*a.sin;
    auto px = a.sin*c.cos*b.sin*f.cos + c.sin*f.sin;
    auto py = a.sin*c.cos*f.sin - c.sin*b.sin*f.cos;
    auto pz = a.cos*c.cos*b.cos*f.cos;
    for (Trig r : rotations) {
        auto co = phi.cos*r.cos - phi.sin*r.sin, si = phi.sin*r.cos + phi.cos*r.sin;
        auto foot_dot = px*co + py*si + pz;
        if (2*(scale - foot_dot.lo) < chord_threshold.lo) return true;
        auto reciprocal = x*co + y*si - z;
        auto v = (b.cos*si).abs_min();
        auto w = (a.sin*b.cos*co - a.cos*b.sin).abs_min();
        auto n = reciprocal.abs_max();
        if (incompatible(n + one_frame_error, v, w)) return true;
    }
    return false;
}

Integer visited = 0;
int deepest = 0;

bool check(Box box, int quadrant_f, int depth) {
    ++visited;
    deepest = std::max(deepest, depth);
    if (exclude(box, quadrant_f)) return true;
    auto width = [](Range r) { return r[1] - r[0]; };
    auto range = std::max_element(box.begin(), box.end(),
        [&](Range l, Range r) { return width(l) < width(r); });
    if (width(*range) <= 1) return false;
    int right = (*range)[1], mid = ((*range)[0] + right) / 2;
    (*range)[1] = mid;
    if (!check(box, quadrant_f, depth+1)) return false;
    *range = {mid, right};
    return check(box, quadrant_f, depth+1);
}

int main() {
    initialize();
    Box domain;
    domain.fill({0, grid});
    for (int k = 0; k < 4; ++k) {
        if (!check(domain, k, 0)) {
            std::cerr << "Unresolved box\n";
            return EXIT_FAILURE;
        }
    }
    std::cout << "Verified five-axis orbit cap: " << visited
              << " boxes, maximum depth " << deepest << '\n';
}
