#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_map>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using namespace std;

using Z = int64_t;
using Mid = array<double, 3>;
constexpr int grid = 32;
constexpr Z scale = 1 << 20;
constexpr int half = 90 * grid;

struct Interval {
    Z lo, hi;
};

using Vec = array<Interval, 3>;

Interval operator+(Interval a, Interval b) { return {a.lo + b.lo, a.hi + b.hi}; }
Interval operator-(Interval a) { return {-a.hi, -a.lo}; }
Interval operator-(Interval a, Interval b) { return a + (-b); }

Z floor_div(Z a, Z b) { return a >= 0 ? a / b : -((-a + b - 1) / b); }
Z ceil_div(Z a, Z b) { return -floor_div(-a, b); }

Interval operator*(Interval a, Interval b) {
    auto products = {a.lo*b.lo, a.lo*b.hi, a.hi*b.lo, a.hi*b.hi};
    return {floor_div(min(products), scale), ceil_div(max(products), scale)};
}

Interval ratio(Interval a, Interval b) {
    if (b.lo <= 0) abort();
    Z low = min(floor_div(a.lo*scale, b.lo), floor_div(a.lo*scale, b.hi));
    Z high = max(ceil_div(a.hi*scale, b.lo), ceil_div(a.hi*scale, b.hi));
    return {low, high};
}

Z magnitude(Interval a) { return max(abs(a.lo), abs(a.hi)); }
Z nearest(Interval a) { return max({Z(0), a.lo, -a.hi}); }
Z square(Z x) { return x*x; }

vector<Interval> sine_table;

Interval sin_at(int a) {
    a %= 4 * half;
    if (a < 0) a += 4 * half;
    if (a >= 2 * half) return -sin_at(a - 2 * half);
    if (a > half) return sin_at(2 * half - a);
    return sine_table[a];
}

bool contains_periodic(int a, int b, int center) {
    return ceil_div(a - center, 4*half) <= floor_div(b - center, 4*half);
}

Interval sine(int a, int b) {
    auto x = sin_at(a), y = sin_at(b);
    Z low = contains_periodic(a, b, -half) ? -scale : min(x.lo, y.lo);
    Z high = contains_periodic(a, b, half) ? scale : max(x.hi, y.hi);
    return {low, high};
}

Interval cosine(int a, int b) { return sine(a + half, b + half); }

struct Range {
    int lo, hi;
    int mid() const { return (lo + hi) / 2; }
};

Mid midpoint(const Vec &x) {
    Mid v;
    for (int j = 0; j < 3; j++) v[j] = (x[j].lo + x[j].hi) / (2.0 * scale);
    return v;
}

// Angles a, b and f are the bearing, inclination and phase.
struct Box {
    Range a, b, f;
    Interval sb, cb, sf, cf;
    Vec u, p, q;     // Direction and the two branch feet at the center.
    Mid um, pm, qm;  // Used only to propose line parameters.
    Box(Range bearing, Range inclination, Range phase) :
        a(bearing), b(inclination), f(phase),
        sb(sine(b.lo,b.hi)), cb(cosine(b.lo,b.hi)),
        sf(sine(f.lo,f.hi)), cf(cosine(f.lo,f.hi)) {
        auto x = sin_at(a.mid()), y = sin_at(a.mid() + half);
        auto s = sin_at(b.mid()), c = sin_at(b.mid() + half);
        auto t = sin_at(f.mid()), g = sin_at(f.mid() + half);
        u = {s*x, -(s*y), c};
        p = {t*y + g*c*x, t*x - g*c*y, -(g*s)};
        q = {t*y - g*c*x, t*x + g*c*y, g*s};
        um = midpoint(u);
        pm = midpoint(p);
        qm = midpoint(q);
    }
};

constexpr Z chord_floor = scale * 7653 / 10000;

// The multiplier of tan((a_j-a_i)/2) decreases in each inclination.
Interval turn_factor(int b, int c) {
    auto denominator = sin_at(half + (b-c)/2);
    if (denominator.lo <= 0) return {-scale, scale};
    auto x = ratio(sin_at(half + (b+c)/2), denominator);
    return {max(-scale, x.lo), min(scale, x.hi)};
}

bool turns_exclude(const Box &a, const Box &b, int sign) {
    constexpr int target = 1438;  // 44.9375 degrees, below 44.98.
    auto lower = turn_factor(a.b.hi, b.b.hi);
    auto upper = turn_factor(a.b.lo, b.b.lo);
    int lo = (b.a.lo - a.a.hi)/2, hi = (b.a.hi - a.a.lo)/2;
    Interval turn = Interval{lower.lo, upper.hi} * ratio(sine(lo,hi), cosine(lo,hi));
    int phase_lo = b.f.lo - a.f.hi, phase_hi = b.f.hi - a.f.lo;
    if (sign < 0) {
        swap(phase_lo, phase_hi);
        phase_lo = -phase_lo;
        phase_hi = -phase_hi;
    }
    int high = (target - phase_hi)/2, low = (target + phase_lo)/2;
    if (low <= 0 || high <= 0) return false;
    return (Interval{turn.hi,turn.hi} * sin_at(half+high)).hi < sin_at(high).lo &&
           (Interval{-turn.lo,-turn.lo} * sin_at(half+low)).hi < sin_at(low).lo;
}

Z square_root_up(Z n) {
    Z k = static_cast<Z>(sqrt(static_cast<double>(n)));
    while (k*k < n) ++k;
    while (k > 0 && (k-1)*(k-1) >= n) --k;
    return k;
}

Z motion_error(const Box &box, int t) {
    // The sample parameter is t/8. Pi is below 355/113.
    Z length = square_root_up((64 + Z(t)*t)*scale*scale);
    Z angles = (box.a.hi-box.a.lo) + (box.b.hi-box.b.lo);
    Z phase = box.f.hi-box.f.lo;
    return ceil_div(355*(length*angles + 8*scale*phase), 8*2*grid*180*113);
}

bool samples_exclude(const Box &a, const Box &b, int sa, int sb, int ta, int tb) {
    Z gap = chord_floor - motion_error(a,ta) - motion_error(b,tb);
    if (gap <= 0) return false;
    const auto &p = sa == 1 ? a.p : a.q;
    const auto &q = sb == 1 ? b.p : b.q;
    Interval t{ta*scale/8,ta*scale/8}, v{tb*scale/8,tb*scale/8};
    Z distance_squared = 0;
    for (int k = 0; k < 3; k++) {
        auto delta = (p[k]-q[k]) + t*a.u[k] - v*b.u[k];
        distance_squared += square(magnitude(delta));
    }
    return distance_squared < square(gap);
}

// Bound the sine or cosine of arg(Y+iX)+phase on an axis-aligned rectangle.
Z bearing_projection(Interval X, Interval Y, int f0, int f1, bool sin_mode) {
    // A possible zero vector leaves this factor unrestricted.
    if (nearest(X)==0 && nearest(Y)==0) return scale;
    const double to_ticks=180.0*grid/acos(-1.0);
    double mid=atan2(double(X.lo+X.hi),double(Y.lo+Y.hi))*to_ticks;
    int lo = 2*half, hi = -2*half;
    for (Z x : {X.lo,X.hi}) for (Z y : {Y.lo,Y.hi}) {
        double angle=atan2(double(x),double(y))*to_ticks;
        if(angle-mid>2*half)angle-=4*half;
        if(angle-mid< -2*half)angle+=4*half;
        lo = min(lo, int(floor(angle)) - 1);
        hi = max(hi, int(ceil(angle)) + 1);
    }
    if(hi-lo>=2*half || hi<lo)return scale;
    auto low_s = sin_at(lo), low_c = sin_at(lo + half);
    auto high_s = sin_at(hi), high_c = sin_at(hi + half);
    // Both supporting-ray inequalities hold for the whole rectangle by linearity.
    // Raw fixed-point products avoid a rounding loss near a tiny transverse component.
    for (Z x:{X.lo,X.hi}) for (Z y:{Y.lo,Y.hi}) {
        if (min(low_c.lo*x,low_c.hi*x)<max(low_s.lo*y,low_s.hi*y))return scale;
        if (max(high_c.lo*x,high_c.hi*x)>min(high_s.lo*y,high_s.hi*y))return scale;
    }
    return min(scale,magnitude(sin_mode?sine(lo+f0,hi+f1):cosine(lo+f0,hi+f1)));
}

bool product_exclude(const Box &p,const Box &q,int sp,int sq) {
    int delta_lo=(q.a.lo-p.a.hi)/2, delta_hi=(q.a.hi-p.a.lo)/2;
    int sum_lo=(p.b.lo+q.b.lo)/2, sum_hi=(p.b.hi+q.b.hi)/2;
    int diff_lo=(p.b.lo-q.b.hi)/2,diff_hi=(p.b.hi-q.b.lo)/2;
    auto ca=cosine(delta_lo,delta_hi),sa=sine(delta_lo,delta_hi);
    auto fp=sp>0?Range{-p.f.hi,-p.f.lo}:p.f;
    auto fq=sq>0?q.f:Range{-q.f.hi,-q.f.lo};
    bool same=sp==sq;
    Z factor1=bearing_projection(cosine(sum_lo,sum_hi)*sa,cosine(diff_lo,diff_hi)*ca,
                                 (fp.lo+fq.lo)/2,(fp.hi+fq.hi)/2,same);
    if(2*factor1<chord_floor)return true;
    Z factor2=bearing_projection(sine(diff_lo,diff_hi)*ca,sine(sum_lo,sum_hi)*sa,
                                 (fp.lo-fq.hi)/2,(fp.hi-fq.lo)/2,same);
    return 2*factor1*factor2<chord_floor*scale;
}

bool compatible_without_product(const Box &i, const Box &j, int s, int t) {
    if (s == t && turns_exclude(i,j,s)) return false;
    int lo = j.a.lo - i.a.hi, hi = j.a.hi - i.a.lo;
    auto sin_a = sine(lo,hi), cos_a = cosine(lo,hi);
    auto sin_b = sine(j.b.lo-i.b.hi, j.b.hi-i.b.lo);
    Interval one{scale,scale}, versine = one-cos_a;
    auto ci = s > 0 ? i.cf : -i.cf, cj = t > 0 ? j.cf : -j.cf;

    // Two transverse components; the signed determinant is enclosed in two forms.
    auto g = sin_b - i.cb*j.sb*versine;
    auto k = -sin_b - j.cb*i.sb*versine;
    auto offset = sin_a*(cj*i.sb-ci*j.sb);
    auto det1 = i.sf*g + j.sf*k + offset;
    auto det2 = (i.sf-j.sf)*sin_b - versine*(i.sf*i.cb*j.sb+j.sf*j.cb*i.sb) + offset;
    auto feet = i.sf*j.sf*cos_a + sin_a*(i.sf*cj*j.cb-ci*j.sf*i.cb)
              + ci*cj*(i.cb*j.cb*cos_a+i.sb*j.sb);
    if (2*(scale-feet.lo)*scale < square(chord_floor)) return false;

    auto directions = i.sb*j.sb*cos_a + i.cb*j.cb;
    Z cross_squared = max({Z(0), scale*scale-square(magnitude(directions)),
                           square(nearest(g)) + square(nearest(sin_a*j.sb)),
                           square(nearest(k)) + square(nearest(sin_a*i.sb))});
    Z determinant = min(magnitude(det1), magnitude(det2));
    using Wide = __int128_t;
    if (Wide(determinant)*determinant*scale*scale < Wide(chord_floor)*chord_floor*cross_squared)
        return false;
    if (samples_exclude(i,j,s,t,0,0)) return false;

    // Rounding this proposal cannot exclude a box. samples_exclude checks the result.
    const auto &p = s == 1 ? i.pm : i.qm;
    const auto &q = t == 1 ? j.pm : j.qm;
    double dot = 0, di = 0, dj = 0;
    for (int axis = 0; axis < 3; axis++) {
        dot += i.um[axis]*j.um[axis];
        di += (p[axis]-q[axis])*i.um[axis];
        dj += (p[axis]-q[axis])*j.um[axis];
    }
    if (abs(dot) < 0.9999999) {
        double a = (dot*dj-di)/(1-dot*dot), b = dj+dot*a;
        if (abs(a) < 64 && abs(b) < 64 &&
            samples_exclude(i,j,s,t,lround(a*8),lround(b*8))) return false;
    }
    return true;
}

using Word = uint64_t;
using Mask = vector<Word>;

void connect(Mask &mask, size_t vertex) { mask[vertex/64] |= Word(1) << (vertex%64); }
bool contains(const Mask &mask, size_t vertex) { return (mask[vertex/64] >> (vertex%64)) & 1; }
size_t vertex_in(size_t block, Word bits) { return 64*block + __builtin_ctzll(bits); }

#ifndef CYLINDER_OUTSIDER_GRAPH_LIBRARY
bool compatible(const Box &i, const Box &j, int s, int t) {
    return compatible_without_product(i,j,s,t) && !product_exclude(i,j,s,t);
}

long long cliques = 0, nodes = 0;

int halfwidth;
bool pivot_possible(const Box &p) {
    auto hi=sine(halfwidth*grid+p.a.lo,(halfwidth+1)*grid+p.a.hi);
    auto lo=sine(halfwidth*grid-p.a.hi,(halfwidth+1)*grid-p.a.lo);
    return hi.hi-p.sf.lo>=chord_floor && lo.hi+p.sf.hi>=chord_floor;
}
struct Node {
    Box box;
    int left=-2, right=-2;
};
vector<Node> tree;
unordered_map<uint64_t,bool> pair_cache;
int outsider_count = 6;
int branch(size_t pos) { return pos < (outsider_count == 4 ? 2u : 3u) ? 1 : -1; }
bool child_pair(int ai,int bi,int s,int t) {
    if (s < t) {
        swap(s,t);
        swap(ai,bi);
    }
    if(s==t && bi<ai)swap(ai,bi);
    // Indices are nonnegative signed ints. The last two bits store branch signs.
    uint64_t key=(uint64_t(ai)<<33)|(uint64_t(bi)<<2)|((s<0)<<1)|(t<0);
    auto it=pair_cache.find(key);
    if(it!=pair_cache.end())return it->second;
    bool ok=compatible(tree[ai].box,tree[bi].box,s,t);
    if(pair_cache.size()>7000000)pair_cache.clear();
    pair_cache.emplace(key,ok);
    return ok;
}
int diameter(const Box &b) {
    return max({b.a.hi-b.a.lo,b.b.hi-b.b.lo,b.f.hi-b.f.lo});
}
void split_node(int index) {
    if (tree[index].left != -2) return;
    auto box=tree[index].box;
    array<Range,3> v{box.a,box.b,box.f};
    int selected=0;
    for (int i = 1; i < 3; ++i) {
        if (v[i].hi - v[i].lo > v[selected].hi - v[selected].lo) selected = i;
    }
    int l = v[selected].lo, h = v[selected].hi;
    // Keep every child endpoint on an eighth of a degree. All half-angle
    // operations below are then exact integer divisions on the finer grid.
    int m = l + 4*((h-l)/8);
    if(m<=l || h<=m)abort();
    int ids[2]={-1,-1};
    for(int n=0;n<2;n++) {
        v[selected]=n?Range{m,h}:Range{l,m};
        Box c{v[0],v[1],v[2]};
        if (pivot_possible(c)) {
            ids[n] = int(tree.size());
            tree.push_back({c});
        }
    }
    tree[index].left = ids[0];
    tree[index].right = ids[1];
}

template<size_t N>
bool fits(const array<int,N>& current,int i,int cid) {
    if(cid<0)return false;
    for(unsigned step=1;step<N;step++) {
        int j=(i+step)%N;
        if(!child_pair(cid,current[j],branch(i),branch(j)))return false;
    }
    return true;
}
template<size_t N>
bool refine_tuple(array<int,N> ids) {
    ++nodes;
    if constexpr (N < 6) {
        // The fixed pivot contributes two axes to both projective caps.
        unsigned tight = 0, loose = 0;
        for (int id : ids) {
            const Range b = tree[id].box.b;
            const int max_inclination = min(b.hi, 2*half-b.lo);
            tight += max_inclination <= 44;      // 1.375 degrees, slope < 1/40
            loose += max_inclination <= 7*grid;  // 7 degrees, slope < 1/8
        }
        if (tight >= 4 || loose >= 5) return false;
    }
    // Split the widest coordinates. Checking all options also propagates forced children
    // before branching. When every admissible child fails, the six boxes are excluded.
    int largest=0;
    for (int id:ids)largest=max(largest,diameter(tree[id].box));
    // At the resolution limit the certificate fails if the box is still possible.
    if (largest < 8) return true;
    int selected=-1, choices[2];
    for(unsigned i=0;i<N;i++) {
        int id=ids[i];
        if(diameter(tree[id].box)<8||diameter(tree[id].box)*2<largest)continue;
        split_node(id);
        int j=tree[id].left,k=tree[id].right;
        bool left=fits(ids,i,j),right=fits(ids,i,k);
        if(!left&&!right)return false;
        if (!left || !right) {
            ids[i] = left ? j : k;
            return refine_tuple(ids);
        }
        if(diameter(tree[id].box)==largest&&selected<0) {
            selected = i;
            choices[0] = j;
            choices[1] = k;
        }
    }
    if(selected<0)abort();
    for (int child : choices) {
        ids[selected] = child;
        if (refine_tuple(ids)) return true;
    }
    return false;
}


template<size_t P>
bool surviving_negative_pair(const Mask &allowed, const vector<Mask> &edges,
                             const array<int,P> &positive) {
    for (size_t a=0; a<allowed.size(); ++a) {
        for (Word xs=allowed[a]; xs; xs&=xs-1) {
            size_t x=vertex_in(a,xs);
            for (size_t b=a; b<allowed.size(); ++b) {
                for (Word ys=allowed[b]&edges[x][b]; ys; ys&=ys-1) {
                    size_t y=vertex_in(b,ys);
                    if (y<=x) continue;
                    array<int,P+2> ids{};
                    copy(positive.begin(),positive.end(),ids.begin());
                    ids[P]=int(x);
                    ids[P+1]=int(y);
                    ++cliques;
                    if (refine_tuple(ids)) return true;
                }
            }
        }
    }
    return false;
}

bool surviving_negative_triangle(const Mask &allowed, const vector<Mask> &edges, size_t i, size_t j, size_t k) {
    for (size_t a = 0; a < allowed.size(); ++a) {
        for (Word xs = allowed[a]; xs; xs &= xs-1) {
            size_t x = vertex_in(a,xs);
            for (size_t b = a; b < allowed.size(); ++b) {
                for (Word ys = allowed[b] & edges[x][b]; ys; ys &= ys-1) {
                    size_t y = vertex_in(b,ys);
                    if (y <= x) continue;
                    for (size_t c = b; c < allowed.size(); ++c) {
                        for (Word zs = allowed[c] & edges[x][c] & edges[y][c]; zs; zs &= zs-1) {
                            size_t z=vertex_in(c,zs);
                            if (z<=y) continue;
                            ++cliques;
                            if (refine_tuple(array<int,6>{int(i),int(j),int(k),int(x),int(y),int(z)})) return true;
                        }
                    }
                }
            }
        }
    }
    return false;
}

bool surviving_six(const vector<Box> &boxes) {
    size_t n = boxes.size(), words = (n+63)/64;
    vector<Mask> positive(n,Mask(words)), negative(n,Mask(words)), cross(n,Mask(words));
    for (size_t i = 0; i < n; ++i) {
        const auto &b = boxes[i];
        // Two same-branch axes in this box would violate the bearing-phase bound.
        if (b.a.hi-b.a.lo + b.f.hi-b.f.lo >= 44*grid) abort();
        for (size_t j = i; j < n; ++j) {
            if (i != j && compatible(b,boxes[j],1,1)) {
                connect(positive[i],j);
                connect(positive[j],i);
            }
            if (i != j && compatible(b,boxes[j],-1,-1)) {
                connect(negative[i],j);
                connect(negative[j],i);
            }
            if (compatible(b,boxes[j],1,-1)) connect(cross[i],j);
            if (i != j && compatible(boxes[j],b,1,-1)) connect(cross[j],i);
        }
    }

    // Every six-pack has a positive triangle. Its common neighbors contain
    // a negative triangle, possibly using a box also visited on the positive branch.
    Mask two_neighbors(words), three_neighbors(words);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i+1; j < n; ++j) {
            if (!contains(positive[i],j)) continue;
            for (size_t w = 0; w < words; ++w)
                two_neighbors[w] = cross[i][w] & cross[j][w];
            if (outsider_count == 4) {
                if (surviving_negative_pair(two_neighbors, negative,
                                            array<int,2>{int(i),int(j)})) return true;
                continue;
            }
            for (size_t v = j/64; v < words; ++v) {
                for (Word ks = positive[i][v] & positive[j][v]; ks; ks &= ks-1) {
                    size_t k = vertex_in(v,ks);
                    if (k <= j) continue;
                    for (size_t w = 0; w < words; ++w)
                        three_neighbors[w] = two_neighbors[w] & cross[k][w];
                    if (outsider_count == 5) {
                        if (surviving_negative_pair(three_neighbors, negative,
                                                    array<int,3>{int(i),int(j),int(k)})) return true;
                    } else if (surviving_negative_triangle(three_neighbors,negative,i,j,k)) return true;
                }
            }
        }
    }
    return false;
}

int main(int argc,char** argv) {
    if (argc != 2 && argc != 3) return 2;
    if (argc == 3) outsider_count = atoi(argv[2]);
    if (outsider_count < 4 || outsider_count > 6) return 2;
    halfwidth = atoi(argv[1]);
    // Below 63 degrees the capacity theorem forces a four-set to split 2+2.
    if (outsider_count == 4 && (halfwidth < 51 || halfwidth > 62)) return 2;
    if (outsider_count >= 5 && (halfwidth < 63 || halfwidth > 89)) return 2;
    int angular_grid;
    Z fixed_scale;
    if (!(cin >> angular_grid >> fixed_scale) || angular_grid != grid || fixed_scale != scale)
        return 2;
    for (int i = 0; i <= half; ++i) {
        Z low, high;
        if (!(cin >> low >> high) || low > high || low < 0 || high > scale) return 2;
        sine_table.push_back({low,high});
    }
    int count;
    if (!(cin >> count) || count < 1 || count > 50000) return 2;
    vector<Box> boxes;
    for (int i = 0; i < count; ++i) {
        int a, b, c, d, e, f;
        if (!(cin >> a >> b >> c >> d >> e >> f)) return 2;
        if (a > b || c > d || e > f || a < -41*grid || b > 41*grid ||
            c < 0 || d > 180*grid || e < -14*grid || f > 14*grid) return 2;
        for (int value : {a,b,c,d,e,f}) if (value % 4 != 0) return 2;
        boxes.emplace_back(Range{a,b},Range{c,d},Range{e,f});
    }
    for (const auto &b : boxes) tree.push_back({b});
    bool kept = surviving_six(boxes);
    cerr << cliques << (outsider_count==6 ? " coarse sextets, " : " coarse tuples, ") << nodes << " refinement nodes\n";
    cout << count << " boxes, " << (kept ? "unresolved" : "excluded") << "\n";
    return kept ? 1 : 0;
}
#endif
