// Exclude three compatible tangent lines whose three foot dots are at least .255.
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

bool excluded(Box box, int depth) {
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
        const Interval x = box[3 + i];
        const Interval next = box[3 + j];
        // At vertex j use the returning edge as first tangent-frame vector.
        const Interval y = next * cosine_numerator + sine_numerator;
        const Interval v = cosine_numerator - next * sine_numerator;
        const Interval f = one - edge;
        const Interval side_sine_squared = one - square(edge);
        const Interval twice_f = f + f;
        const Interval slack = twice_f - clearance_squared;
        if (((one + square(x)) * slack).high < (side_sine_squared * square(x)).low)
            return true;
        if (((square(y) + square(v)) * slack).high < (side_sine_squared * square(y)).low)
            return true;
        const Interval left = (clearance_squared - square(f)) * square(y - x * v)
                             + clearance_squared * side_sine_squared * square(x * y);
        const Interval right = (twice_f * slack) * (x * y * v);
        if (left.low > right.high) return true;
    }
    if (depth >= 105) return false;

    // Split a widest coordinate after scaling the dot and slope ranges.
    int coordinate = 0;
    Int best = -1;
    for (int i = 0; i < 6; ++i) {
        const Int width = (box[i].high - box[i].low) * (i < 3 ? 12 : 1);
        if (width > best) {
            best = width;
            coordinate = i;
        }
    }
    const Int mid = (box[coordinate].low + box[coordinate].high) / 2;
    Box lower = box;
    lower[coordinate].high = mid;
    box[coordinate].low = mid;
    return excluded(lower, depth + 1) && excluded(box, depth + 1);
}

int main() {
    Box root;
    for (int i = 0; i < 3; ++i) {
        root[i] = {255000, 707200};
        root[3 + i] = {-6500000, 6500000};
    }
    const bool success = excluded(root, 0);
    std::cout << (success ? "Excluded" : "Unresolved") << ", nodes " << nodes
              << ", maximum depth " << greatest_depth << '\n';
    return success ? 0 : 1;
}
