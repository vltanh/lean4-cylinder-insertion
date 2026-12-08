// Exact interval exclusion for one regular six-axis orbit and one arbitrary line.
// Compile with -fsanitize=undefined -fno-sanitize-recover=all.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <utility>

using Integer = std::int64_t;
constexpr Integer scale = 1LL << 22;

struct Interval {
    Integer low;
    Integer high;
};

constexpr Interval one{scale, scale};
constexpr Interval zero{0, 0};
constexpr Interval positive_unit{0, scale};

Interval operator+(Interval a, Interval b) { return {a.low + b.low, a.high + b.high}; }
Interval operator-(Interval a) { return {-a.high, -a.low}; }
Interval operator-(Interval a, Interval b) { return a + (-b); }

Integer floor_scaled(Integer p) {
    return p >= 0 ? p / scale : -((-p + scale - 1) / scale);
}

Integer ceil_scaled(Integer p) { return -floor_scaled(-p); }

Interval operator*(Interval a, Interval b) {
    const auto products = {a.low*b.low, a.low*b.high, a.high*b.low, a.high*b.high};
    return {floor_scaled(std::min(products)), ceil_scaled(std::max(products))};
}

Interval square(Interval a) {
    const auto left = a.low*a.low;
    const auto right = a.high*a.high;
    const auto minimum = a.low <= 0 && a.high >= 0 ? 0 : std::min(left, right);
    return {floor_scaled(minimum), ceil_scaled(std::max(left, right))};
}

Integer floor_sqrt(Integer n) {
    Integer r = static_cast<Integer>(std::sqrt(static_cast<double>(n)));
    while ((r+1)*(r+1) <= n) ++r;
    while (r*r > n) --r;
    return r;
}

Interval root(Interval a) {
    if (a.high < 0) std::abort();
    const auto lo = floor_sqrt(std::max<Integer>(0, a.low)*scale);
    const auto hi = floor_sqrt(a.high*scale);
    return {lo, hi + (hi*hi < a.high*scale)};
}

Interval rational(Integer numerator, Integer denominator) {
    if (numerator < 0 || denominator <= 0) std::abort();
    const auto lo = numerator*scale/denominator;
    return {lo, lo + (lo*denominator != numerator*scale)};
}

const auto half = rational(1, 2);
const auto quarter = rational(1, 4);
const auto three_quarters = rational(3, 4);
const auto sin_sixty = root(three_quarters);
using Box = std::array<Interval, 5>;

struct Check {
    Interval clearance_squared;
    Interval tolerance;
    std::uint64_t visited = 0;
    int maximum_depth = 0;

    bool excludes(const Box& box, int hemisphere) const {
        const auto [c, b, e, g, y] = box;
        const auto c_squared = square(c);
        const auto s_squared = one - c_squared;
        const auto bearing_squared = one - square(b);
        // Unnormalized Pluecker inequality for two neighbors of the six-orbit.
        const auto adjacent = s_squared *
            (c_squared*bearing_squared - clearance_squared*(three_quarters + quarter*c_squared));
        if ((adjacent + tolerance).high < 0) return true;

        const auto s = root(s_squared);
        const auto bearing = root(bearing_squared);
        const auto f = root(one - square(e));
        const auto cos_bearing = root(one - square(g));
        const auto k = hemisphere > 0 ? cos_bearing : -cos_bearing;
        const auto x = root(one - square(y));

        const auto numerator_cos = s*g*e + f*bearing*c;
        const auto numerator_sin = s*k + f*b;
        const auto numerator_const = c*g*f + e*bearing*s;
        const auto direction_const = c*e;
        const auto direction_cos = s*f;
        const auto foot_cos = bearing*g - c*b*e*k;
        const auto foot_sin = c*b*g + bearing*e*k;
        const auto foot_const = s*b*f*k;

        // First three rotations. Negating both entries gives the other three.
        const std::array<std::pair<Interval, Interval>, 3> angles{{
            {x, y},
            {half*x - sin_sixty*y, half*y + sin_sixty*x},
            {-half*x - sin_sixty*y, -half*y + sin_sixty*x}
        }};
        for (auto [cosine, sine] : angles) {
            const auto foot = foot_cos*cosine + foot_sin*sine;
            const auto rotation = numerator_cos*cosine + numerator_sin*sine;
            const auto direction = direction_cos*cosine;
            for (int sign : {-1, 1}) {
                const auto foot_dot = (sign > 0 ? foot : -foot) - foot_const;
                if (foot_dot.low > (one - half*(clearance_squared - tolerance)).high) return true;
                const auto q = (sign > 0 ? rotation : -rotation) - numerator_const;
                const auto dot = direction_const + (sign > 0 ? direction : -direction);
                const auto residual = square(q) - clearance_squared*(one - square(dot));
                if ((residual + tolerance).high < 0) return true;
            }
        }
        return false;
    }

    bool covers(const Box& box, int hemisphere, int depth) {
        ++visited;
        maximum_depth = std::max(maximum_depth, depth);
        if (excludes(box, hemisphere)) return true;

        auto width = [&](int j) { return box[j].high - box[j].low; };
        int split = 0;
        for (int j = 1; j < 5; ++j) {
            if (width(j) > width(split)) split = j;
        }
        if (width(split) <= 1 || depth >= 100) return false;
        const auto middle = (box[split].low + box[split].high)/2;
        auto lower = box;
        auto upper = box;
        lower[split].high = middle;
        upper[split].low = middle;
        return covers(lower, hemisphere, depth + 1) && covers(upper, hemisphere, depth + 1);
    }
};

int main() {
    const Box initial{positive_unit, positive_unit, positive_unit,
                      Interval{-scale, scale}, Interval{-scale/2, scale/2}};
    for (auto check : {Check{square(rational(733, 1000)), zero},
                       Check{square(three_quarters), rational(1, 100)}}) {
        if (!check.covers(initial, 1, 0) || !check.covers(initial, -1, 0)) {
            std::cerr << "Unresolved box\n";
            return EXIT_FAILURE;
        }
        std::cout << "Excluded " << check.visited << " boxes or descendants; maximum depth "
                  << check.maximum_depth << "\n";
    }
}
