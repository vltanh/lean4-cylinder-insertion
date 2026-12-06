// A closed interval [lo / scale, hi / scale] has integer endpoints in scaled units.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <vector>

using Integer = std::int64_t;
constexpr Integer scale = 10000000;
struct Interval { Integer lo, hi; };
constexpr Interval zero{0, 0}, one{scale, scale}, two{2 * scale, 2 * scale};

Integer floor_div(Integer a, Integer b) {
    if (b <= 0) throw std::runtime_error("nonpositive denominator");
    return a / b - (a % b < 0);
}
Integer ceil_div(Integer a, Integer b) { return -floor_div(-a, b); }

Interval operator+(Interval a, Interval b) { return {a.lo + b.lo, a.hi + b.hi}; }
Interval operator-(Interval a) { return {-a.hi, -a.lo}; }
Interval operator-(Interval a, Interval b) { return a + (-b); }
Interval operator*(Interval a, Interval b) {
    auto range = std::minmax({a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi});
    return {floor_div(range.first, scale), ceil_div(range.second, scale)};
}
Interval square(Interval a) {
    auto result = a * a;
    if (a.lo <= 0 && a.hi >= 0) result.lo = 0;
    return result;
}
Interval half(Interval a) { return {floor_div(a.lo, 2), ceil_div(a.hi, 2)}; }
Interval inverse(Interval a) {
    if (a.lo <= 0) throw std::runtime_error("division by zero");
    return {floor_div(scale*scale, a.hi), ceil_div(scale*scale, a.lo)};
}
Integer integer_root(Integer a) {
    if (a < 0) throw std::runtime_error("negative radicand");
    Integer k = static_cast<Integer>(std::sqrt(static_cast<double>(a)));
    while (k*k > a) --k;
    while ((k+1)*(k+1) <= a) ++k;
    return k;
}
Interval root(Interval a) {
    return {integer_root(a.lo * scale), integer_root(a.hi * scale) + 1};
}
bool misses_zero(Interval a) { return a.lo > 0 || a.hi < 0; }

using Vector = std::array<Interval, 3>;
Vector operator-(const Vector& a, const Vector& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
Interval dot(const Vector& a, const Vector& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
Interval norm2(const Vector& a) { return square(a[0]) + square(a[1]) + square(a[2]); }
Vector cross(const Vector& a, const Vector& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}

struct Frame { Vector foot, binormal, direction; };
struct Angle { Interval parameter; int quadrant; };
Angle angle_bin(int index, int bins_per_quadrant) {
    int i = index % bins_per_quadrant;
    return {{floor_div(i*scale, bins_per_quadrant), ceil_div((i+1)*scale, bins_per_quadrant)},
            index / bins_per_quadrant};
}
Interval radius_bin(int i, int count) {
    return {765*scale/1000 + floor_div(105*scale*i, 1000*count),
            765*scale/1000 + ceil_div(105*scale*(i+1), 1000*count)};
}

Frame trace(Interval radius, Angle angle) {
    // On the first quadrant t = tan(theta/2). Its sine increases and cosine decreases.
    auto sine = [](Interval t) { return two*t*inverse(one+square(t)); };
    auto cosine = [](Interval t) { return (one-square(t))*inverse(one+square(t)); };
    const Interval left{angle.parameter.lo, angle.parameter.lo};
    const Interval right{angle.parameter.hi, angle.parameter.hi};
    Interval s{sine(left).lo, sine(right).hi}, c{cosine(right).lo, cosine(left).hi};
    Interval k2 = radius*(two-radius), k = root(k2);
    Interval b = root(two*radius + square(radius) + k2*square(c));
    if (angle.quadrant & 1) c = -c;
    if (angle.quadrant & 2) s = -s;
    Vector p{one-half(square(radius)+k2*square(c)), half(k*s*b), k*c};
    Vector derivative{k2*c*s, half(k*c*(b-k2*square(s)*inverse(b))), -(k*s)};
    Interval factor = inverse(root(norm2(derivative)));
    Vector u{derivative[0]*factor, derivative[1]*factor, derivative[2]*factor};
    return {p, cross(u,p), u};
}

// Apply F_a diag(1, sign, sign) F_b^T to a coordinate unit vector.
Vector transported(const Frame& a, const Frame& b, int column, bool reverse) {
    Interval p = b.foot[column], m = b.binormal[column], u = b.direction[column];
    if (reverse) { m = -m; u = -u; }
    Vector result;
    for (int j=0; j<3; ++j)
        result[j] = a.foot[j]*p + a.binormal[j]*m + a.direction[j]*u;
    return result;
}

bool too_close(const Vector& p, const Vector& u, const Vector& q, const Vector& v,
               Interval radius_squared) {
    const Vector difference = p-q;
    if (norm2(difference).hi < radius_squared.lo) return true;
    const Vector normal = cross(u,v);
    return square(dot(difference,normal)).hi < (radius_squared * norm2(normal)).lo;
}

struct Box { Interval radius; std::array<Angle,3> angles; };
struct Counts { std::uint64_t visited=0, excluded=0; int max_depth=0; };

bool rejects_shared_pair(const Box& box, bool reverse) {
    Interval radius = box.radius, rr = square(radius);
    Frame c = trace(radius,box.angles[0]), d = trace(radius,box.angles[2]);
    if (too_close(c.foot,c.direction,d.foot,d.direction,rr)) return true;
    Frame second = trace(radius,box.angles[1]);
    Vector p = transported(c, second, 0, reverse), u = transported(c, second, 2, reverse);
    constexpr Vector x{one,zero,zero}, z{zero,zero,one};
    if (too_close(x,z,p,u,rr)) return true;
    Interval h = dot(d.foot,u);
    return misses_zero(two-rr-two*dot(d.foot,p)-square(h)) ||
           misses_zero(dot(d.direction,p)+h*dot(d.direction,u));
}

bool check_box(Box left, bool reverse, int depth, Counts& counts) {
    ++counts.visited;
    counts.max_depth = std::max(counts.max_depth,depth);
    if (rejects_shared_pair(left, reverse)) { ++counts.excluded; return true; }
    if (depth >= 32) return false;

    Box right = left;
    Interval *lower = &left.radius, *upper = &right.radius;
    for (int j=0; j<3; ++j) {
        Interval& value = left.angles[j].parameter;
        if (value.hi-value.lo > lower->hi-lower->lo) {
            lower = &value;
            upper = &right.angles[j].parameter;
        }
    }
    const Integer midpoint = (lower->lo+lower->hi)/2;
    lower->hi = upper->lo = midpoint;
    return check_box(left,reverse,depth+1,counts) && check_box(right,reverse,depth+1,counts);
}

bool check_four_on_trace() {
    constexpr int bins = 40, radii = 32, cells = 4*bins;
    for (int k=0; k<radii; ++k) {
        Interval radius = radius_bin(k,radii);
        std::vector<Frame> frames;
        for (int i=0; i<cells; ++i) frames.push_back(trace(radius,angle_bin(i,bins)));
        std::array<std::array<bool,cells>,cells> edge{};
        for (int i=0; i<cells; ++i) for (int j=i; j<cells; ++j) {
            edge[i][j] = !too_close(frames[i].foot,frames[i].direction,
                                    frames[j].foot,frames[j].direction,square(radius));
            if (i==j && edge[i][i]) return false;
        }
        for (int i=0; i<cells; ++i) for (int j=i+1; j<cells; ++j) if (edge[i][j])
            for (int a=j+1; a<cells; ++a) if (edge[i][a] && edge[j][a])
                for (int b=a+1; b<cells; ++b)
                    if (edge[i][b] && edge[j][b] && edge[a][b]) return false;
    }
    return true;
}

int main() {
    if (!check_four_on_trace()) {
        std::cerr << "unresolved four-neighbor trace\n";
        return 1;
    }
    std::cout << "four on one trace excluded\n";
    constexpr int bins = 8;
    Counts counts;
    for (int k=0; k<8; ++k) {
        for (int i=0; i<bins; ++i) for (int j=0; j<4*bins; ++j) for (int h=0; h<4*bins; ++h)
            for (bool reverse : {false,true}) {
                Box box{radius_bin(k,8), {angle_bin(i,bins), angle_bin(j,bins), angle_bin(h,bins)}};
                if (!check_box(box,reverse,0,counts)) {
                    std::cerr << "unresolved shared-neighbor box\n";
                    return 1;
                }
            }
    }
    std::cout << "excluded: boxes " << counts.visited << ", leaves " << counts.excluded
              << ", maximum depth " << counts.max_depth << "\n";
}
