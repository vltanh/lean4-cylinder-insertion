// Two incident foot dots at least 1/2 force the opposite dot below 3/20.
// Build with -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <string>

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

struct Bearing { Interval along, transverse; };
using Charts = std::array<int, 3>;

// A line is unoriented, so the transverse component may be nonnegative.
// Scale the larger absolute component to one. Chart zero has transverse = 1.
Bearing bearing(Interval variable, int chart) {
    if (chart == 0) return {variable, one};
    const Interval along = {chart * scale, chart * scale};
    return {along, variable};
}

bool excluded(Box box, const Charts& charts, int depth) {
    ++nodes;
    greatest_depth = std::max(greatest_depth, depth);
    // The three edge dot products are in increasing order.
    for (int i = 1; i < 3; ++i) box[i].low = std::max(box[i].low, box[i-1].low);
    for (int i = 1; i >= 0; --i) box[i].high = std::min(box[i].high, box[i+1].high);
    for (int i = 0; i < 3; ++i) if (box[i].high < box[i].low) return true;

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
        const auto [x, b] = bearing(box[3 + i], charts[i]);
        const auto [next, nb] = bearing(box[3 + j], charts[j]);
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
        const Int width = (box[i].high - box[i].low) * (i < 3 ? 3 : 1);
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

int main(int argc, char** argv) {
    Int opposite = 150000;
    Int incident = 500000;
    if (argc == 2 && std::string(argv[1]) == "--degree") {
        opposite = 131200;
        incident = 490000;
    } else if (argc == 2 && std::string(argv[1]) == "--cycle") {
        opposite = 146000;
        incident = 477000;
    } else if (argc != 1) {
        std::cerr << "Expected no arguments, --degree, or --cycle.\n";
        return 2;
    }
    Box root;
    root[0] = {opposite, 707200};
    root[1] = root[2] = {incident, 707200};
    for (int a = -1; a <= 1; ++a) {
        for (int b = -1; b <= 1; ++b) {
            for (int c = -1; c <= 1; ++c) {
                const Charts charts = {a, b, c};
                for (int i = 0; i < 3; ++i)
                    root[i + 3] = {charts[i] == 0 ? -scale : 0, scale};
                if (!excluded(root, charts, 0)) {
                    std::cout << "Unresolved bearing chart\n";
                    return 1;
                }
            }
        }
    }
    std::cout << "Excluded, nodes " << nodes << ", maximum depth "
              << greatest_depth << '\n';
    return 0;
}
