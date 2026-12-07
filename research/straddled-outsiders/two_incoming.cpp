// Three parallel pairs A, B and P with A straddling B and P, and B straddling P.
#define CYLINDER_OUTSIDER_GRAPH_LIBRARY
#include "six_outsiders.cpp"
#include <map>
#include <tuple>
#include <string>
using W = uint64_t;
struct SignedBox {
    Box p;
    int s, ext;
};
vector<SignedBox> base_boxes;
vector<vector<char>> pair_signs, pivot_signs;
int order[7][7][7], crossing[7][7][2][2];
int crossing_orientation, order_orientation;
uint64_t flexible;

int sign_mask(int s) {
    return s == 0 ? 3 : s > 0 ? 1 : 2;
}

int interval_sign(int l, int r) {
    return l > 0 ? 1 : r < 0 ? 2 : 3;
}

int pivot_determinant(int i, int j) {
    auto a = base_boxes[i].p.a, b = base_boxes[j].p.a;
    auto det = sine(b.lo - a.hi, b.hi - a.lo);
    return interval_sign(det.lo, det.hi);
}

int feasible_signs(const Box &i, const Box &j, int s, int t) {
    if (s == t && max({abs(i.f.lo), abs(i.f.hi), abs(j.f.lo), abs(j.f.hi)}) <= 14 * grid && turns_exclude(i, j, s))
        return false;
    int lo = j.a.lo - i.a.hi, hi = j.a.hi - i.a.lo;
    auto sin_a = sine(lo, hi), cos_a = cosine(lo, hi);
    auto sin_b = sine(j.b.lo - i.b.hi, j.b.hi - i.b.lo);
    Interval one{scale, scale}, versine = one - cos_a;
    auto ci = s > 0 ? i.cf : -i.cf, cj = t > 0 ? j.cf : -j.cf;
    // Two transverse components; the signed determinant is enclosed in two forms.
    auto g = sin_b - i.cb * j.sb * versine;
    auto k = -sin_b - j.cb * i.sb * versine;
    auto offset = sin_a * (cj * i.sb - ci * j.sb);
    auto det1 = i.sf * g + j.sf * k + offset;
    auto det2 = (i.sf - j.sf) * sin_b - versine * (i.sf * i.cb * j.sb + j.sf * j.cb * i.sb) + offset;
    auto feet = i.sf * j.sf * cos_a + sin_a * (i.sf * cj * j.cb - ci * j.sf * i.cb)
        + ci * cj * (i.cb * j.cb * cos_a + i.sb * j.sb);
    if (2 * (scale - feet.lo) * scale < square(chord_floor))
        return false;
    auto directions = i.sb * j.sb * cos_a + i.cb * j.cb;
    Z cross_squared = max({Z(0), scale * scale - square(magnitude(directions)), square(nearest(g))
        + square(nearest(sin_a * j.sb)), square(nearest(k)) + square(nearest(sin_a * i.sb))});
    Z determinant = min(magnitude(det1), magnitude(det2));
    using Wide = __int128_t;
    if (Wide(determinant) * determinant * scale * scale < Wide(chord_floor) * chord_floor * cross_squared)
        return false;
    if (samples_exclude(i, j, s, t, 0, 0))
        return false;
    // Rounding this proposal cannot exclude a box. samples_exclude checks the result.
    const auto &p = s == 1 ? i.pm : i.qm;
    const auto &q = t == 1 ? j.pm : j.qm;
    double dot = 0, di = 0, dj = 0;
    for (int axis = 0; axis < 3; axis++) {
        dot += i.um[axis] * j.um[axis];
        di += (p[axis] - q[axis]) * i.um[axis];
        dj += (p[axis] - q[axis]) * j.um[axis];
    }
    if (abs(dot) < 0.9999999) {
        double a = (dot * dj - di) / (1 - dot * dot), b = dj + dot * a;
        if (abs(a) < 64 && abs(b) < 64 && samples_exclude(i, j, s, t, lround(a * 8), lround(b * 8)))
            return false;
    }
    if (product_exclude(i, j, s, t))
        return 0;
    int signs = 0;
    Z upper = min(det1.hi, det2.hi), lower = max(det1.lo, det2.lo);
    if (upper >= 0 && Wide(upper) * upper * scale * scale >= Wide(chord_floor) * chord_floor * cross_squared)
        signs |= 1;
    if (lower <= 0 && Wide(lower) * lower * scale * scale >= Wide(chord_floor) * chord_floor * cross_squared)
        signs |= 2;
    return signs;
}
const int pivot = 2;
// The coorientation of an incoming pair is set by its first foot.
int root[6];

int orientation(int g, int i) {
    return crossing_orientation * crossing[pivot][g][0][0] * (base_boxes[i].ext ? -base_boxes[i].ext : 1);
}

bool edge(int g, int i, int g0, int h, int j, int h0) {
    int og = orientation(g, g < 2 ? root[g] : i), oh = orientation(h, h < 2 ? root[h] : j);
    return (pair_signs[i][j] & sign_mask(crossing_orientation * og * oh * crossing[g][h][g0][h0]))
        && (pivot_signs[i][j] & sign_mask(order_orientation * og * oh * order[pivot][g][h]));
}
using Big = __int128_t;

bool nested_tilt_ok(int g, int i, int h, int j, int k, int l) {
    auto d =[&](int x, int v1, int y, int v2) {
        if (x == 2 || y == 2) {
            auto a = base_boxes[x == 2 ? v2 : v1].p.sb;
            return Interval{square(nearest(a)), square(magnitude(a))};
        }
        const auto &a = base_boxes[v1].p, &b = base_boxes[v2].p;
        auto t = a.cb * b.cb + a.sb * b.sb * cosine(a.a.lo - b.a.hi, a.a.hi - b.a.lo);
        return Interval{max(Z(0), scale * scale - square(magnitude(t))), max(Z(0),
            scale * scale - square(nearest(t)))};
    };
    auto arrow =[](int g, int h) {
        return g < 3 && crossing[g][h][0][0] != crossing[g][h][1][0];
    };
    for (int u = 0; u < 3; u++)
        for (int a = 0; a < 3; a++)
            if (u != a) {
                int b = 3 - u - a;
                int groups[3] = {g, h, k}, idx[3] = {i, j, l};
                if (groups[a] >= 3 || !arrow(groups[u], groups[a]) || !arrow(groups[u], groups[b]))
                    continue;
                auto first = d(groups[u], idx[u], groups[a], idx[a]), second = d(groups[u], idx[u], groups[b],
                    idx[b]);
                if (!arrow(groups[a], groups[b]))
                    swap(first, second);
                if (Big(first.lo) * 10000 * 10000 > Big(second.hi) * 4845 * 4845)
                    return false;
            }
    return true;
}

// The determinant is expanded in the three polar angles and bearing differences.
bool triangle_ok(int g, int i, int h, int j, int k, int l) {
    if (!nested_tilt_ok(g, i, h, j, k, l))
        return false;
    const auto &a = base_boxes[i].p, &b = base_boxes[j].p, &c = base_boxes[l].p;
    auto val = a.cb * b.sb * c.sb * sine(c.a.lo - b.a.hi, c.a.hi - b.a.lo)
        + b.cb * c.sb * a.sb * sine(a.a.lo - c.a.hi, a.a.hi - c.a.lo)
        + c.cb * a.sb * b.sb * sine(b.a.lo - a.a.hi, b.a.hi - a.a.lo);
    int e = order_orientation * order[g][h][k] * orientation(g, i) * orientation(h, j) * orientation(k, l);
    return e == 0 || (e > 0 ? val.hi >= 0 : val.lo <= 0);
}

bool mixed_family = false;
bool locked_homogeneous_pairs = false;
bool lock_first_phase = false;
int pair_minimum(int g) { return (mixed_family ? (g == 0 ? 45 : 99) : (g == 0 ? 99 : 152)) * grid; }

struct TiltRatio { int pivot, smaller, larger; };
vector<TiltRatio> tilt_ratios;

void derive_tilt_ratios() {
    auto straddles = [](int p, int q) {
        return p < 3 && crossing[p][q][0][0] != crossing[p][q][1][0];
    };
    for (int a = 0; a < 3; ++a)
        for (int b = 0; b < 3; ++b) {
            if (a == b || !straddles(a, b)) continue;
            for (int c = 0; c < 6; ++c) {
                if (a == c || b == c || !straddles(a, c) || straddles(c, b)) continue;
                if (straddles(b, c)) tilt_ratios.push_back({a, b, c});
                else tilt_ratios.push_back({a, c, b});
            }
        }
}

Interval tilt_squared(int i, int j, const array<const Box*,6>& boxes) {
    if (i == pivot || j == pivot) {
        auto box = boxes[i == pivot ? j : i];
        if (!box) return {0, scale * scale};
        return {square(nearest(box->sb)), square(magnitude(box->sb))};
    }
    auto a = boxes[i], b = boxes[j];
    if (!a || !b) return {0, scale * scale};
    auto dot = a->cb * b->cb + a->sb * b->sb * cosine(a->a.lo - b->a.hi, a->a.hi - b->a.lo);
    return {max(Z(0), scale * scale - square(magnitude(dot))),
            max(Z(0), scale * scale - square(nearest(dot)))};
}

bool possible_tilts(const array<const Box*,6>& boxes) {
    for (const auto &r : tilt_ratios) {
        auto lower = tilt_squared(r.pivot, r.smaller, boxes).lo;
        auto upper = tilt_squared(r.pivot, r.larger, boxes).hi;
        if (Big(lower) * 10000 * 10000 > Big(upper) * 4845 * 4845) return false;
    }
    return true;
}

// Group 0 straddles nobody. Normalize its minor foot separation to 45 degrees.
bool mixed_width(int g, const Box& a, const Box& b) {
    int lo = a.f.lo - b.f.hi, hi = a.f.hi - b.f.lo;
    int w = pair_minimum(g);
    if (g == 0) {
        for (int difference : {w, -w, 4 * half - w, w - 4 * half})
            if (lo <= difference && difference <= hi) return true;
        return false;
    }
    return (hi >= w && lo <= 4 * half - w) || (-lo >= w && -hi <= 4 * half - w);
}

int band;
vector<SignedBox> refined_boxes;
map<tuple<int, int, bool>, int> child_cache;
unordered_map<uint64_t, int> sign_cache;

int child_box(int id, int dim, bool side) {
    auto key = make_tuple(id, dim, side);
    auto it = child_cache.find(key);
    if (it != child_cache.end())
        return it->second;
    auto w = refined_boxes[id];
    array<Range, 3> t{w.p.a, w.p.b, w.p.f};
    auto [l, h] = t[dim];
    int m = l + 4 * ((h - l) / 8);
    if (m <= l || m >= h)
        abort();
    t[dim] = side ? Range{m, h} : Range{l, m};
    SignedBox q{Box(t[0], t[1], t[2]), w.s, w.ext};
    auto &p = q.p;
    auto plus = sine(band * grid + p.a.lo, (band + 1) * grid + p.a.hi), minus = sine(band * grid - p.a.hi, (band
        + 1) * grid - p.a.lo);
    bool valid = w.ext > 0 ? (p.sf.hi - plus.lo >= chord_floor
        && p.sf.hi + minus.hi >= chord_floor) : w.ext < 0 ? (plus.hi - p.sf.lo >= chord_floor
        && -minus.lo - p.sf.lo >= chord_floor) : (plus.hi - p.sf.lo >= chord_floor
        && minus.hi + p.sf.hi >= chord_floor);
    int j = -1;
    if (valid) {
        j = refined_boxes.size();
        refined_boxes.push_back(q);
    }
    return child_cache[key] = j;
}

// Displacement from the low exterior foot to the high exterior foot.
Vec endpoint_difference(const SignedBox &p, const SignedBox &q) {
    const SignedBox &a = p.ext > 0 ? p : q, &b = p.ext > 0 ? q : p;
    auto &u = a.p;
    auto X = a.p.sf - b.p.sf, Y = a.p.cf - b.p.cf;
    auto c = cosine(u.a.lo, u.a.hi), z = sine(u.a.lo, u.a.hi);
    return {X * c + Y * u.cb * z, X * z - Y * u.cb * c, -(Y * u.sb)};
}

// A nested projection separates both endpoint differences by at least 2d.
bool can_straddle(const Vec &u, const Vec &base_boxes) {
    Z best = 0;
    for (int t = 0; t < 3; t++)
        best += square(magnitude(u[t] - base_boxes[t]));
    return best >= 4 * square(chord_floor);
}

// Each unresolved full assignment is bisected on its widest independent coordinate.
long long nodes;
int groups[7] = {0, 0, 1, 1, 3, 4, 5};
// Recheck the same crossing and determinant constraints on the refined boxes.
bool check(const array<int, 7> & ids) {
    int orient[7];
    for (int i = 0; i < 7; i++) {
        if (ids[i] < 0)
            return false;
        int root = i == 1 || i == 3 ? i - 1 : i;
        auto &b = refined_boxes[ids[root]];
        orient[i] = crossing_orientation * crossing[2][groups[i]][0][0] * (b.ext ? -b.ext : 1);
    }
    if (locked_homogeneous_pairs) {
        for (int g = 0; g < 2; ++g) {
            auto &a = refined_boxes[ids[2*g]].p, &b = refined_boxes[ids[2*g+1]].p;
            if (b.f.lo != a.f.lo + 45 * grid || b.f.hi != a.f.hi + 45 * grid)
                abort();
        }
    } else if (mixed_family) {
        array<const Box*,6> boxes{};
        for (int i : {0, 2, 4, 5, 6}) boxes[groups[i]] = &refined_boxes[ids[i]].p;
        if (!possible_tilts(boxes)) return false;
        for (int g = 0; g < 2; ++g)
            if (!mixed_width(g, refined_boxes[ids[2*g]].p, refined_boxes[ids[2*g+1]].p))
                return false;
    } else {
        if (!can_straddle(endpoint_difference(refined_boxes[ids[0]], refined_boxes[ids[1]]),
            endpoint_difference(refined_boxes[ids[2]], refined_boxes[ids[3]])))
            return false;
        for (int k = 0; k < 2; k++) {
            int i = 2 * k;
            auto &a = refined_boxes[ids[i]], &b = refined_boxes[ids[i + 1]];
            int width = (k == 0 ? 99 : 152) * grid;
            int dlo = a.p.f.lo - b.p.f.hi, dhi = a.p.f.hi - b.p.f.lo;
            if (a.ext < 0) {
                swap(dlo, dhi);
                dlo = -dlo;
                dhi = -dhi;
            }
            if (dhi < width || dlo > 4 * half - width)
                return false;
        }
    }
    for (int i = 0; i < 7; i++)
        for (int j = i + 1; j < 7; j++) {
            if (groups[i] == groups[j])
                continue;
            auto &a = refined_boxes[ids[i]], &b = refined_boxes[ids[j]];
            uint64_t pair = (uint64_t(min(ids[i], ids[j])) << 32) |(unsigned) max(ids[i], ids[j]);
            auto [it, fresh] = sign_cache.try_emplace(pair);
            if (fresh)
                it->second = feasible_signs(a.p, b.p, a.s, b.s);
            int si = i == 1 || i == 3, sj = j == 1 || j == 3;
            if (!(it->second & sign_mask(crossing_orientation * orient[i] * orient[j] * crossing[groups[i]][groups[j]][si][sj])))
                return false;
            if (si || sj)
                continue;
            auto delta = sine(b.p.a.lo - a.p.a.hi, b.p.a.hi - a.p.a.lo);
            if (!(interval_sign(delta.lo, delta.hi) & sign_mask(order_orientation * orient[i] * orient[j] * order[2][groups[i]][groups[j]])))
                return false;
            for (int k = j + 1; k < 7; k++)
                if (k != 1 && k != 3 && groups[k] != groups[j]) {
                    auto &c = refined_boxes[ids[k]];
                    auto val = a.p.cb * b.p.sb * c.p.sb * sine(c.p.a.lo - b.p.a.hi, c.p.a.hi - b.p.a.lo)
                        + b.p.cb * c.p.sb * a.p.sb * sine(a.p.a.lo - c.p.a.hi, a.p.a.hi - c.p.a.lo)
                        + c.p.cb * a.p.sb * b.p.sb * delta;
                    if (!(interval_sign(val.lo, val.hi) & sign_mask(order_orientation * orient[i] * orient[j] * orient[k] * order[groups[i]][groups[j]][groups[k]])))
                        return false;
                }
        }
    if (sign_cache.size() > 4000000)
        sign_cache.clear();
    return true;
}

bool refine(array<int, 7> ids) {
    ++nodes;
    if (!check(ids))
        return false;
    int big = 0, own = -1, dim = -1;
    for (int i = 0; i < 7; i++) {
        if ((locked_homogeneous_pairs && (i == 1 || i == 3)) || (lock_first_phase && i == 1)) continue;
        auto &p = refined_boxes[ids[i]].p;
        array<Range, 3> t{p.a, p.b, p.f};
        for (int d = (i == 1 || i == 3) ? 2 : 0; d < 3; d++) {
            int width = t[d].hi - t[d].lo;
            if (width > big) {
                big = width;
                own = i;
                dim = d;
            }
        }
    }
    if (big < 8)
        return true;
    for (bool way :{false, true}) {
        auto q = ids;
        q[own] = child_box(q[own], dim, way);
        if ((own == 0 || own == 2) && (dim < 2 || locked_homogeneous_pairs || (lock_first_phase && own == 0)))
            q[own + 1] = child_box(q[own + 1], dim, way);
        if (refine(q))
            return true;
    }
    return false;
}
struct Incoming {
    int a, b;
    int width;
    Vec chord;
};
vector<Incoming> eligible_pairs[2];
size_t assignments;

void read_order(string shape, W w) {
    int index = 0;
    for (int mask = 0; mask < 64; mask++)
        if (__builtin_popcount((unsigned) mask) == 3) {
            for (int i = 0; i < 6; i++)
                for (int j = 0; j < 6; j++)
                    for (int k = 0; k < 6; k++)
                        if (((1 << i) |(1 << j) |(1 << k)) == mask)
                            order[i][j][k] = (flexible >> index) & 1 ? 0
                                : 1 - 2 * (((w >> index) & 1) ^(i > j) ^(i > k) ^(j > k));
            index++;
        }
    index = 7;
    for (int g = 0; g < 6; g++)
        for (int h = g + 1; h < 6; h++) {
            int t = shape[index++] - '0';
            for (int a = 0; a < 2; a++)
                for (int b = 0; b < 2; b++)
                    crossing[g][h][a][b] = crossing[h][g][b][a] = 1 - 2 * ((t & 1) ^(t / 2 == 1 && a) ^(t / 2 == 2
                        && b));
        }
}

bool unresolved_order(string shape, W w) {
    read_order(shape, w);
    if (mixed_family) derive_tilt_ratios();
    for (const auto &A : eligible_pairs[0])
        for (const auto &B : eligible_pairs[1]) {
                    if (!mixed_family && !can_straddle(A.chord, B.chord)) continue;
                    root[0] = A.a;
                    root[1] = B.a;
                    for (int m :{- 1, 1})
                        for (int t :{- 1, 1}) {
                            crossing_orientation = m;
                            order_orientation = t;
                            array<const Box*,6> boxes{};
                            boxes[0] = &base_boxes[A.a].p;
                            boxes[1] = &base_boxes[B.a].p;
                            if (!possible_tilts(boxes) || !nested_tilt_ok(2, -1, 0, A.a, 1, B.a) || !edge(0, A.a, 0, 1, B.a, 0)
                                || !edge(0, A.b, 1, 1, B.a, 0) || !edge(0, A.a, 0, 1, B.b, 1)
                                || !edge(0, A.b, 1, 1, B.b, 1))
                                continue;
                            array<vector<int>, 3> sets;
                            bool any = true;
                            for (int g = 3; g < 6; g++) {
                                bool middle = crossing[2][g][0][0] != crossing[2][g][1][0];
                                for (int i = 0; i < (int)base_boxes.size(); i++) {
                                    if (mixed_family && !middle && base_boxes[i].ext != 1) continue;
                                    boxes[g] = &base_boxes[i].p;
                                    if (middle == (!base_boxes[i].ext) && possible_tilts(boxes) && edge(0, A.a, 0, g, i, 0)
                                        && edge(0, A.b, 1, g, i, 0) && edge(1, B.a, 0, g, i, 0)
                                        && edge(1, B.b, 1, g, i, 0) && triangle_ok(0, A.a, 1, B.a, g, i))
                                        sets[g - 3].push_back(i);
                                    }
                                boxes[g] = nullptr;
                                if (sets[g - 3].empty()) {
                                    any = false;
                                    break;
                                }
                            }
                            if (!any)
                                continue;
                            for (int i : sets[0])
                                for (int j : sets[1]) {
                                    if (!edge(3, i, 0, 4, j, 0) || !triangle_ok(0, A.a, 3, i, 4, j)
                                        || !triangle_ok(1, B.a, 3, i, 4, j))
                                        continue;
                                    for (int k : sets[2])
                                        if (edge(3, i, 0, 5, k, 0) && edge(4, j, 0, 5, k, 0)
                                            && triangle_ok(0, A.a, 3, i, 5, k) && triangle_ok(0, A.a, 4, j, 5, k)
                                            && triangle_ok(1, B.a, 3, i, 5, k) && triangle_ok(1, B.a, 4, j, 5, k)
                                            && triangle_ok(3, i, 4, j, 5, k)) {
                                            ++assignments;
                                            if (refine({A.a, A.b, B.a, B.b, i, j, k}))
                                                return true;
                                        }
                                }
                        }
                }
    return false;
}

bool read_cover(int max_bearing) {
    int gr, sc;
    if (!(cin >> gr >> sc) || sc != scale || gr != grid)
        return false;
    for (int i = 0; i <= half; i++) {
        Z l, r;
        if (!(cin >> l >> r) || l > r || l < 0 || r > scale)
            return false;
        sine_table.push_back({l, r});
    }
    int n;
    if (!(cin >> n) || n < 1 || n > 20000)
        return false;
    for (int i = 0; i < n; i++) {
        int a, b, c, d, f, g, s, e;
        if (!(cin >> a >> b >> c >> d >> f >> g >> s >> e))
            return false;
        if (a > b || c > d || f > g || a < - 41 * grid || b > max_bearing * grid || c < 0 || d > 180 * grid
            || f < - 180 * grid || g > 180 * grid || abs(s) != 1 || abs(e) > 1 || (e != 0 && s != 1))
            return false;
        for (int x :{a, b, c, d, f, g})
            if (x % 4)
                return false;
        base_boxes.push_back({Box({a, b}, {c, d}, {f, g}), s, e});
    }
    auto keep =[&](const SignedBox &w) {
        auto &p = w.p;
        auto plus = sine(band * grid + p.a.lo, (band + 1) * grid
            + p.a.hi), minus = sine(band * grid - p.a.hi, (band + 1) * grid - p.a.lo);
        return w.ext > 0 ? (p.sf.hi - plus.lo >= chord_floor
            && p.sf.hi + minus.hi >= chord_floor) : w.ext < 0 ? (plus.hi - p.sf.lo >= chord_floor
            && -minus.lo - p.sf.lo >= chord_floor) : (plus.hi - p.sf.lo >= chord_floor
            && minus.hi + p.sf.hi >= chord_floor);
    };
    base_boxes.erase(remove_if(base_boxes.begin(), base_boxes.end(),[&](const SignedBox &w) {
                return!keep(w);
                }), base_boxes.end());
    n = base_boxes.size();
    pair_signs.assign(n, vector<char>(n));
    pivot_signs = pair_signs;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            pivot_signs[i][j] = pivot_determinant(i, j);
        }
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++)
            pair_signs[i][j] = pair_signs[j][i] = feasible_signs(base_boxes[i].p, base_boxes[j].p, base_boxes[i].s,
                base_boxes[j].s);
    return true;
}

#ifndef CYLINDER_INCOMING_LIBRARY
int main(int argc, char* * argv) {
    if (argc != 5)
        return 2;
    band = atoi(argv[1]);
    const string shape = argv[2];
    W word = stoull(argv[3]);
    flexible = stoull(argv[4]);
    mixed_family = shape == "012333-000002033213000" || shape == "012333-000002003123100";
    if (band < 80 || band > 89 || shape.size() != 22 || (!mixed_family && shape.substr(0, 7) != "122333-") || word >= (1 << 20)
        || flexible >= (1 << 20))
        return 2;
    for (size_t k = 7; k < shape.size(); k++)
        if (shape[k] < '0' || shape[k] > '5')
            return 2;
    if (!mixed_family && (shape[7] < '2' || shape[7] > '3' || shape[8] < '2' || shape[8] > '3' || shape[12] < '2' || shape[12] > '3'))
        return 2;
    if (!read_cover(131)) return 2;
    int n = base_boxes.size();
    for (int a = 0; a < n; a++)
        if (base_boxes[a].ext)
            for (int b = 0; b < n; b++) {
                auto &p = base_boxes[a].p, &q = base_boxes[b].p;
                if (!base_boxes[b].ext || p.a.lo != q.a.lo || p.b.lo != q.b.lo) continue;
                if (mixed_family) {
                    // The homogeneous pair must be negative and the incoming pair has opposite signs.
                    int g = base_boxes[a].ext == base_boxes[b].ext ? 0 : 1;
                    if (g == 0 && (base_boxes[a].ext != -1 || p.f.lo > q.f.hi)) continue;
                    // In these two shapes group 1 straddles the pivot and a singleton
                    // that the pivot also straddles. Its pivot tilt has sine below .4845.
                    if (g == 1 && Big(square(nearest(p.sb))) * 10000 * 10000
                            > Big(scale) * scale * 4845 * 4845) continue;
                    if (mixed_width(g, p, q)) eligible_pairs[g].push_back({a, b, 0, {}});
                    continue;
                }
                if (base_boxes[a].ext != -base_boxes[b].ext) continue;
                auto d = cosine(p.f.lo - q.f.hi, p.f.hi - q.f.lo);
                if (2 * (scale - d.lo) * scale < square(chord_floor))
                    continue;
                int lo = p.f.lo - q.f.hi, hi = p.f.hi - q.f.lo;
                if (base_boxes[a].ext < 0) {
                    swap(lo, hi);
                    lo = -lo;
                    hi = -hi;
                }
                int width = min(hi, 4 * half - lo);
                for (int g = 0; g < 2; ++g)
                    if (width >= pair_minimum(g))
                        eligible_pairs[g].push_back({a, b, width, endpoint_difference(base_boxes[a], base_boxes[b])});
            }
    refined_boxes = base_boxes;
    bool unresolved = unresolved_order(shape, word);
    cerr << eligible_pairs[0].size() << " first choices, " << eligible_pairs[1].size() << " second choices, " << assignments << " coarse assignments, " << nodes << " refinements";
    cout << (unresolved ? "unresolved" : "excluded") << endl;
    return unresolved ? 1 : 0;
}

#endif
