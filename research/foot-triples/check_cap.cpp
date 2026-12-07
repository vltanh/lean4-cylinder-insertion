// Three compatible tangency feet cannot be in one cap of height at least 19/25.
// Build with -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>

using Int = std::int64_t;
constexpr Int scale = 1000000;

struct Interval {
    Int low;
    Int high;
};

using Box = std::array<Interval, 6>;
constexpr Interval one = {scale, scale};
constexpr Interval clearance_squared = {585600, 585600};

Interval operator+(Interval a, Interval b) {
    return {a.low + b.low, a.high + b.high};
}

Interval operator-(Interval a, Interval b) {
    return {a.low - b.high, a.high - b.low};
}

Interval operator*(Interval a, Interval b) {
    const std::array<Int, 4> products = {
        a.low * b.low, a.low * b.high, a.high * b.low, a.high * b.high
    };
    const auto bounds = std::minmax_element(products.begin(), products.end());
    const Int low = *bounds.first;
    const Int high = *bounds.second;
    return {low / scale - (low % scale < 0), high / scale + (high % scale > 0)};
}

Interval square(Interval a) {
    if (a.low < 0 && a.high > 0) {
        const Int magnitude = std::max(-a.low, a.high);
        const Interval endpoint = {magnitude, magnitude};
        return {0, (endpoint * endpoint).high};
    }
    return a * a;
}

Int integer_root(Int x) {
    Int a = static_cast<Int>(std::sqrt(static_cast<double>(x)));
    while ((a + 1) * (a + 1) <= x) ++a;
    while (a * a > x) --a;
    return a;
}

Interval nonnegative_root(Interval a) {
    return {
        integer_root(std::max<Int>(0, a.low * scale)),
        integer_root(std::max<Int>(0, a.high * scale)) + 1
    };
}

std::uint64_t nodes = 0;
int greatest_depth = 0;

constexpr Int pole = 760000;
constexpr Int weight_sum = 1000;

// Any convex combination of three feet in this cap has norm at least pole/scale.
// Use integer upper bounds for all dots, so each witness applies to the whole box.
bool violates_cap(const Box& box) {
    const Int x = box[0].high, y = box[1].high, z = box[2].high;
    // Row sums of the adjugate of the Gram matrix, used only to propose weights.
    const Int a = (scale-y) * (scale+y-x-z);
    const Int b = (scale-z) * (scale+z-x-y);
    const Int c = (scale-x) * (scale+x-y-z);
    if (std::min({a, b, c}) <= 0) return false;
    const Int sum = a + b + c;
    const Int u = (weight_sum * a + sum / 2) / sum;
    const Int v = (weight_sum * b + sum / 2) / sum;
    const Int w = weight_sum - u - v;
    if (w < 0) return false;
    const Int norm_upper = scale * (u*u + v*v + w*w)
                         + 2 * (u*v*x + v*w*y + w*u*z);
    static_assert(weight_sum * weight_sum == scale);
    return norm_upper < pole*pole;
}

struct Bearing { Interval along, transverse; };

Bearing bearing(Interval parameter, bool first_chart) {
    return first_chart ? Bearing{one, parameter} : Bearing{parameter, one};
}

bool excluded(Box box, unsigned charts, int depth) {
    ++nodes;
    greatest_depth = std::max(greatest_depth, depth);
    // The three edge dot products are in increasing order.
    for (int i = 1; i < 3; ++i) box[i].low = std::max(box[i].low, box[i-1].low);
    for (int i = 1; i >= 0; --i) box[i].high = std::min(box[i].high, box[i+1].high);
    for (int i = 0; i < 3; ++i) if (box[i].high < box[i].low) return true;

    if (violates_cap(box)) return true;

    const Interval product = box[0] * box[1] * box[2];
    const Interval determinant = one + product + product
                                - square(box[0]) - square(box[1]) - square(box[2]);
    if (determinant.high < 0) return true;
    const Interval sine_numerator = nonnegative_root(determinant);
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3;
        const int k = (i + 2) % 3;
        const Interval edge = box[i];
        const Interval cosine_numerator = box[k] - edge * box[j];
        const auto [x, b] = bearing(box[3 + i], (charts >> i) & 1U);
        const auto [next, nb] = bearing(box[3 + j], (charts >> j) & 1U);
        // At vertex j use the returning edge as first tangent-frame vector.
        const Interval y = next * cosine_numerator + nb * sine_numerator;
        const Interval v = nb * cosine_numerator - next * sine_numerator;
        const Interval f = one - edge;
        const Interval side_sine_squared = one - square(edge);
        const Interval twice_f = f + f;
        const Interval slack = twice_f - clearance_squared;
        if (((square(b) + square(x)) * slack).high < (side_sine_squared * square(x)).low)
            return true;
        if (((square(y) + square(v)) * slack).high < (side_sine_squared * square(y)).low)
            return true;
        const Interval left = (clearance_squared - square(f)) * square(b * y - x * v)
                             + clearance_squared * side_sine_squared * square(x * y);
        const Interval right = (twice_f * slack) * (b * x * y * v);
        if (left.low > right.high) return true;
    }
    if (depth >= 105) return false;

    // Split a widest coordinate after scaling the dot and slope ranges.
    int coordinate = 0;
    Int best = -1;
    for (int i = 0; i < 6; ++i) {
        const Int width = (box[i].high - box[i].low) * (i < 3 ? 4 : 1);
        if (width > best) {
            best = width;
            coordinate = i;
        }
    }
    const Int mid = (box[coordinate].low + box[coordinate].high) / 2;
    Box lower = box;
    lower[coordinate].high = mid;
    box[coordinate].low = mid;
    return excluded(lower, charts, depth + 1) && excluded(box, charts, depth + 1);
}

int main() {
    Box root;
    // A common pole forces pair dots >= 2*(19/25)^2-1.
    for (int i = 0; i < 3; ++i) {
        root[i] = {155200, 707200};
        root[i + 3] = {-scale, scale};
    }
    for (unsigned charts = 0; charts < 8; ++charts) {
        if (!excluded(root, charts, 0)) {
            std::cout << "Unresolved bearing chart " << charts << '\n';
            return 1;
        }
    }
    std::cout << "Excluded, nodes " << nodes << ", maximum depth "
              << greatest_depth << '\n';
    return 0;
}
