#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128;
constexpr Integer scale = Integer{1} << 24;
constexpr int maximum_depth = 66;

struct Interval { Integer lo, hi; };
using Quaternion = std::array<Interval, 4>;
using Box = std::array<Interval, 3>;
using Corners = std::array<Integer, 8>;

Integer floor_scaled(Wide x) {
    return x >= 0 ? x / scale : -((-x + scale - 1) / scale);
}

Interval add(Interval a, Interval b) { return {a.lo + b.lo, a.hi + b.hi}; }
Interval subtract(Interval a, Interval b) { return {a.lo - b.hi, a.hi - b.lo}; }

Interval multiply(Interval a, Interval b) {
    const std::array<Wide, 4> ends{Wide(a.lo)*b.lo, Wide(a.lo)*b.hi,
                                    Wide(a.hi)*b.lo, Wide(a.hi)*b.hi};
    auto [low, high] = std::minmax_element(ends.begin(), ends.end());
    return {floor_scaled(*low), -floor_scaled(-*high)};
}

Interval square(Interval a) {
    Integer u = std::abs(a.lo), v = std::abs(a.hi);
    Integer low = a.lo <= 0 && a.hi >= 0 ? 0 : std::min(u, v);
    Integer high = std::max(u, v);
    return {floor_scaled(Wide(low)*low), -floor_scaled(-Wide(high)*high)};
}

struct Pair {
    Interval axis, foot;  // w²+y² and x²+z²
    bool separated;
};

Pair check_pair(const Quaternion& q, Integer numerator, Integer denominator) {
    auto w = square(q[0]), x = square(q[1]), y = square(q[2]), z = square(q[3]);
    auto axis = add(w, y), foot = add(x, z);
    Wide d = Wide(denominator)*denominator, n = Wide(numerator)*numerator;
    // Each factor of x/(x+y) * z/(w+z) is monotone in its two arguments.
    bool skew_test = 4*d*x.hi*z.hi >= n*(x.hi+y.lo)*(w.lo+z.hi);
    bool chord_test = (4*d-n)*foot.hi >= n*axis.lo;
    return {axis, foot, skew_test && chord_test};
}

Quaternion relative(const Quaternion& a, const Quaternion& b) {
    Quaternion q{};
    for (int j = 0; j < 4; ++j) q[0] = add(q[0], multiply(a[j], b[j]));
    for (int i = 0; i < 3; ++i) {
        int j = (i+1)%3, k = (i+2)%3;
        q[i+1] = subtract(subtract(multiply(a[0], b[i+1]), multiply(a[i+1], b[0])),
                          subtract(multiply(a[j+1], b[k+1]), multiply(a[k+1], b[j+1])));
    }
    return q;
}

bool can_be_farther(const Pair& other, const Pair& closest) {
    return Wide(other.foot.hi)*closest.axis.hi >= Wide(closest.foot.lo)*other.axis.lo;
}

struct Anchor { Quaternion pose; Pair pair; Integer lower; };

int chart, side, volume;
Integer cap_num, cap_den, anchor_floor = 0;
Integer dot_lower_num = 109, dot_lower_den = 200;
Integer weight_num = 0, weight_den = 1;
int anchor_depth;
long long nodes = 0, linear_nodes = 0;
std::vector<Anchor> anchors;
std::vector<std::array<std::vector<Integer>, 2>> fields;

bool below_foot_cap(const Pair& pair) {
    return Wide(cap_den+cap_num)*pair.foot.hi >= Wide(cap_den-cap_num)*pair.axis.lo;
}

bool possible_anchor(const Pair& pair) {
    // (axis-foot)/(axis+foot) must reach the certified closest-foot lower bound.
    return pair.separated && Wide(dot_lower_den+dot_lower_num)*pair.foot.lo
                          <= Wide(dot_lower_den-dot_lower_num)*pair.axis.hi && below_foot_cap(pair);
}

std::array<Quaternion, 2> halves(Quaternion left, int depth) {
    Quaternion right = left;
    int axis = 1 + depth%3;
    Integer middle = (left[axis].lo + left[axis].hi)/2;
    left[axis].hi = right[axis].lo = middle;
    return {left, right};
}

// A Bernstein coefficient bounds the homogeneous numerator. Divide by the
// homogeneous norm N^L with outward rounding in units of the same precision.
Integer quotient_lower(Integer coefficient, const Quaternion& q) {
    if (!weight_num) return coefficient;
    Interval norm{0, 0};
    for (const auto& x : q) norm = add(norm, square(x));
    Interval power{scale, scale};
    for (int i = 0; i < side/2; ++i) power = multiply(power, norm);
    Wide numerator = Wide(coefficient)*scale;
    Integer denominator = coefficient >= 0 ? power.hi : power.lo;
    if (denominator <= 0) throw std::runtime_error("Invalid quaternion norm");
    return numerator >= 0 ? numerator/denominator : -((-numerator+denominator-1)/denominator);
}

Quaternion outsider(const Box& box) {
    Quaternion q{};
    for (int i = 0, j = 0; i < 4; ++i) q[i] = i == chart ? Interval{scale, scale} : box[j++];
    return q;
}

bool excluded(Integer outside, Integer anchor) {
    return Wide(weight_den)*outside + Wide(weight_num)*anchor > 0;
}

void split_field(int axis, const Integer* field, Integer* left, Integer* right);

void collect_anchors(const Quaternion& q, int depth, const Integer* field) {
    Pair pair = check_pair(q, 76536, 100000);
    if (!possible_anchor(pair)) return;
    if (depth == anchor_depth) {
        Integer lower = field ? quotient_lower(*std::min_element(field, field+volume), q) : 0;
        anchors.push_back({q, pair, lower});
        return;
    }
    int axis = depth%3;
    auto children = halves(q, depth);
    if (!field) {
        for (const auto& child : children) collect_anchors(child, depth+1, nullptr);
        return;
    }
    auto& both = fields[depth];
    split_field(axis, field, both[0].data(), both[1].data());
    for (int i = 0; i < 2; ++i) collect_anchors(children[i], depth+1, both[i].data());
}

bool possible_extension(const Quaternion& q, const Pair& pair, const Quaternion& anchor,
                        int depth, int limit) {
    Pair first = check_pair(anchor, 76536, 100000);
    if (!possible_anchor(first) || !can_be_farther(pair, first)) return false;
    Pair second = check_pair(relative(anchor, q), 7653, 10000);
    if (!second.separated || !can_be_farther(second, first)) return false;
    if (depth == limit) return true;
    for (const auto& child : halves(anchor, depth))
        if (possible_extension(q, pair, child, depth+1, limit)) return true;
    return false;
}

std::vector<int> compatible(const Quaternion& q, const std::vector<int>& candidates,
                            int refinement, Integer outside_lower) {
    Pair pair = check_pair(q, 7653, 10000);
    if (!pair.separated || !below_foot_cap(pair)) return {};
    std::vector<int> keep;
    for (int i : candidates) {
        const auto& anchor = anchors[i];
        if (weight_num && excluded(outside_lower, anchor.lower)) continue;
        if (!can_be_farther(pair, anchor.pair)) continue;
        Pair second = check_pair(relative(anchor.pose, q), 7653, 10000);
        if (!second.separated || !can_be_farther(second, anchor.pair)) continue;
        if (!refinement || possible_extension(q, pair, anchor.pose, 0, refinement))
            keep.push_back(i);
    }
    return keep;
}

Integer lower_mean(Integer a, Integer b) {
    Integer sum = a + b;
    return sum/2 - (sum < 0 && sum%2 != 0);
}

std::array<Box, 2> split_box(Box left, int axis) {
    Box right = left;
    left[axis].hi = right[axis].lo = (left[axis].lo + left[axis].hi)/2;
    return {left, right};
}

void split_field(int axis, const Integer* field, Integer* left, Integer* right) {
    int stride = axis == 0 ? side*side : axis == 1 ? side : 1;
    for (int start = 0; start < volume; ++start) {
        if ((start/stride)%side) continue;
        Integer row[42];
        for (int j = 0; j < side; ++j) row[j] = field[start+j*stride];
        left[start] = row[0];
        right[start+(side-1)*stride] = row[side-1];
        for (int k = 1; k < side; ++k) {
            for (int j = 0; j < side-k; ++j) row[j] = lower_mean(row[j], row[j+1]);
            left[start+k*stride] = row[0];
            right[start+(side-1-k)*stride] = row[side-1-k];
        }
    }
}

// Elevating a trilinear polynomial to degree n evaluates it on the i/n grid.
// Subtract the largest necessary constant from all corners to minorize the field.
Corners linear_minorant(const Integer* field) {
    int n = side-1;
    Integer denominator = Integer(n)*n*n;
    Corners corners;
    for (int i = 0; i < 8; ++i)
        corners[i] = field[n*((i&4 ? side*side : 0)+(i&2 ? side : 0)+(i&1))];
    Wide error = 0;
    for (int i = 0; i < side; ++i) {
        Wide along_x[4];
        for (int k = 0; k < 4; ++k)
            along_x[k] = Wide(corners[k])*(n-i) + Wide(corners[k+4])*i;
        for (int j = 0; j < side; ++j) {
            Wide a = along_x[0]*(n-j) + along_x[2]*j;
            Wide b = along_x[1]*(n-j) + along_x[3]*j;
            for (int k = 0; k < side; ++k)
                error = std::min(error, Wide(field[(i*side+j)*side+k])*denominator
                                        - a*(n-k) - b*k);
        }
    }
    Integer shift = -((-error+denominator-1)/denominator);
    for (auto& x : corners) x += shift;
    return corners;
}

bool linear_cover(const Box& box, const Corners& field, const std::vector<int>& candidates,
                  int depth, int until) {
    ++linear_nodes;
    Quaternion q = outsider(box);
    Integer outside_lower = quotient_lower(*std::min_element(field.begin(), field.end()), q);
    if (excluded(outside_lower, anchor_floor)) return true;
    int refine = depth < 26 ? 0 : depth < 35 ? 6 : 15;
    auto keep = compatible(q, candidates, refine, outside_lower);
    if (keep.empty()) return true;
    if (depth >= until) return false;
    int axis = depth%3, mask = 1 << (2-axis);
    Corners left = field, right = field;
    for (int i = 0; i < 8; ++i)
        if (!(i&mask)) left[i|mask] = right[i] = lower_mean(field[i], field[i|mask]);
    auto children = split_box(box, axis);
    return linear_cover(children[0], left, keep, depth+1, until)
        && linear_cover(children[1], right, keep, depth+1, until);
}

bool cover(const Box& box, const Integer* field, const std::vector<int>& candidates, int depth) {
    ++nodes;
    Quaternion q = outsider(box);
    Integer outside_lower = quotient_lower(*std::min_element(field, field+volume), q);
    if (excluded(outside_lower, anchor_floor)) return true;
    int refine = depth < 23 ? 0 : depth < 35 ? 6 : 18;
    auto keep = compatible(q, candidates, refine, outside_lower);
    if (keep.empty()) return true;
    if (depth >= 12 && depth%3 == 0 &&
        linear_cover(box, linear_minorant(field), keep, depth, std::min(depth+12, maximum_depth)))
        return true;
    if (depth >= maximum_depth) return false;
    int axis = depth%3;
    auto children = split_box(box, axis);
    auto& child_fields = fields[depth];
    split_field(axis, field, child_fields[0].data(), child_fields[1].data());
    return cover(children[0], child_fields[0].data(), keep, depth+1)
        && cover(children[1], child_fields[1].data(), keep, depth+1);
}

int main(int argc, char** argv) {
    if (argc >= 12 && std::string(argv[argc-3]) == "--lower") {
        dot_lower_num = std::stoll(argv[argc-2]);
        dot_lower_den = std::stoll(argv[argc-1]);
        if (dot_lower_den <= 0 || dot_lower_den > 1000000000 ||
            dot_lower_num < 0 || dot_lower_num >= dot_lower_den) return 2;
        argc -= 3;
    }
    int cube_depth = 3;
    if ((argc == 11 || argc == 14) && std::string(argv[argc-2]) == "--depth") {
        cube_depth = std::stoi(argv[argc-1]);
        argc -= 2;
    }
    if ((argc != 9 && argc != 12) || cube_depth < 3 || cube_depth > 12) return 2;
    const int grid = 1 << cube_depth;
    // Aim for width 1/256 along each anchor coordinate before covering outsiders.
    anchor_depth = 3*std::max(0,8-cube_depth);
    if (argc == 12) {
        weight_num = std::stoll(argv[10]);
        weight_den = std::stoll(argv[11]);
        if (weight_num <= 0 || weight_num > weight_den || weight_den > 1000000000) return 2;
    }
    chart = std::stoi(argv[2]);
    side = std::stoi(argv[3]);
    cap_num = std::stoll(argv[7]);
    cap_den = std::stoll(argv[8]);
    // In weighted mode N^L in units of 2^-24 is at most 4^19 * 2^24.
    if ((chart != 0 && chart != 3) || side < 2 || side > 41 ||
        (weight_num && (side > 39 || side%2 == 0)) ||
        cap_num <= 0 || cap_num >= cap_den || cap_den > 1000000000) return 2;
    volume = side*side*side;
    std::vector<Integer> root(volume);
    std::ifstream input(argv[1], std::ios::binary);
    if (!input.read(reinterpret_cast<char*>(root.data()), volume*sizeof(Integer)) ||
        input.peek() != std::char_traits<char>::eof()) return 2;
    for (Integer x : root)
        if (x <= -(Integer{1}<<59) || x >= (Integer{1}<<59)) return 2;

    Quaternion anchor{};
    anchor[0] = {scale, scale};
    for (int i = 1; i < 4; ++i) {
        Integer corner = std::stol(argv[3+i]);
        if (corner < 0 || corner >= grid) return 2;
        anchor[i] = {corner*(scale/grid), (corner+1)*(scale/grid)};
    }
    fields.resize(maximum_depth);
    for (auto& level : fields) for (auto& field : level) field.resize(volume);
    if (weight_num) {
        std::vector<Integer> hroot(volume), left(volume), right(volume);
        std::ifstream hinput(argv[9], std::ios::binary);
        if (!hinput.read(reinterpret_cast<char*>(hroot.data()), volume*sizeof(Integer)) ||
            hinput.peek() != std::char_traits<char>::eof()) return 2;
        for (Integer x : hroot)
            if (x <= -(Integer{1}<<59) || x >= (Integer{1}<<59)) return 2;
        // The root is [corner/grid,(corner+1)/grid] on all three axes
        // of the scalar-coordinate quaternion chart [-1,1]^3.
        for (int axis = 0; axis < 3; ++axis) {
            int address = std::stoi(argv[4+axis])+grid;
            for (int bit = cube_depth; bit >= 0; --bit) {
                split_field(axis, hroot.data(), left.data(), right.data());
                hroot.swap((address>>bit)&1 ? right : left);
            }
        }
        collect_anchors(anchor, 0, hroot.data());
        if (!anchors.empty()) {
            anchor_floor = anchors[0].lower;
            for (const auto& item : anchors) anchor_floor = std::min(anchor_floor, item.lower);
        }
    } else {
        collect_anchors(anchor, 0, nullptr);
    }
    std::vector<int> candidates(anchors.size());
    for (size_t i = 0; i < candidates.size(); ++i) candidates[i] = i;
    Box box{{{-scale, scale}, {-scale, scale}, {-scale, scale}}};
    bool closed = cover(box, root.data(), candidates, 0);
    std::cout << (closed ? "Excluded" : "Unresolved") << " chart " << chart << " with "
              << nodes << " Bernstein boxes and " << linear_nodes << " trilinear boxes.\n";
    return closed ? 0 : 1;
}
