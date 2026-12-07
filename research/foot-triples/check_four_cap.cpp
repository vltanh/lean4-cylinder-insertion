// Exclude four tangent lines with all four feet in a fixed spherical cap.
// Integer bounds decide every rejection. Floating point only suggests witnesses.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

using Integer = std::int64_t;
using Wide = __int128_t;
using Vector = std::array<Integer, 3>;
constexpr Integer scale = 1 << 24;
constexpr Integer line_scale = 2048;
constexpr Integer disk_radius = 61 * scale / 128;
constexpr int shards = 16;

struct Interval { Integer low, high; };
using Box = std::array<Interval, 3>;
Interval point(Integer n) { return {n,n}; }
Integer floor_ratio(Integer a, Integer b) { return a/b - (a%b < 0); }
Integer ceil_ratio(Integer a, Integer b) { return a/b + (a%b > 0); }
Interval operator+(Interval a, Interval b) { return {a.low+b.low,a.high+b.high}; }
Interval operator-(Interval a, Interval b) { return {a.low-b.high,a.high-b.low}; }

Interval operator*(Interval a, Interval b) {
    const std::array<Integer,4> products{a.low*b.low,a.low*b.high,a.high*b.low,a.high*b.high};
    const auto bounds = std::minmax_element(products.begin(),products.end());
    return {floor_ratio(*bounds.first,scale),ceil_ratio(*bounds.second,scale)};
}

Interval quotient(Interval a, Interval b) {
    if (b.low <= 0) throw std::runtime_error("Nonpositive denominator");
    return {std::min(floor_ratio(a.low*scale,b.low),floor_ratio(a.low*scale,b.high)),
            std::max(ceil_ratio(a.high*scale,b.low),ceil_ratio(a.high*scale,b.high))};
}

Integer ceil_root(Integer n) {
    Integer r = static_cast<Integer>(std::sqrt(static_cast<double>(n)));
    while (r*r < n) ++r;
    while (r > 0 && (r-1)*(r-1) >= n) --r;
    return r;
}

Integer dot(Vector a, Vector b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
Integer min_abs(Interval x) { return std::max({Integer(0),x.low,-x.high}); }

// Bound the unit circle chord in a rational half-angle chart.
Integer arc_error(Interval x, Integer half_width) {
    const Integer k = min_abs(x);
    return ceil_ratio(2*half_width*scale,scale+floor_ratio(k*k,scale));
}

struct Foot { Vector center; Integer error; };
struct Cell {
    Box box;
    Vector foot, direction;
    Integer foot_rounding = 0, direction_rounding = 0;
    Integer rotation_error, bearing_error;
    int kind, foot_id, split_index = 0, left = -1, right = -1;
    bool inside = true;
};

std::vector<Cell> cells;
std::vector<Foot> feet;
std::map<std::array<Integer,5>,int> foot_ids;

int make_cell(Box box, int kind) {
    Cell c{};
    c.box = box;
    c.kind = kind;
    Vector mid, width;
    for (int i=0;i<3;++i) {
        mid[i]=(box[i].low+box[i].high)/2;
        width[i]=std::max(mid[i]-box[i].low,box[i].high-mid[i]);
    }
    const Interval zero=point(0), one=point(scale), two=point(2*scale);
    Interval x,y;
    if (kind==0) {
        x=point(disk_radius);
        y=zero;
        c.rotation_error=0;
    } else if (kind==1) {
        const Interval v=point(mid[0]), denominator=one+v*v;
        x=quotient(zero-two*point(disk_radius)*v,denominator);
        y=quotient(point(disk_radius)*(one-v*v),denominator);
        c.rotation_error=ceil_ratio(2*disk_radius*arc_error(box[0],width[0]),scale);
    } else {
        const Integer dx=min_abs(box[0]), dy=min_abs(box[1]);
        c.inside=(dx*dx+dy*dy<=disk_radius*disk_radius);
        x=point(mid[0]);
        y=point(mid[1]);
        c.rotation_error=2*ceil_root(width[0]*width[0]+width[1]*width[1]);
    }
    const Interval t=point(mid[2]), rr=x*x+y*y, den=one+rr, td=one+t*t;
    const Interval a=quotient(one-t*t,td), b=quotient(two*t,td);
    const std::array<Interval,3> foot{quotient(two*x,den),quotient(two*y,den),
                                      quotient(one-rr,den)};
    const std::array<Interval,3> direction{
        quotient((one-x*x+y*y)*a-two*x*y*b,den),
        quotient((one+x*x-y*y)*b-two*x*y*a,den),quotient(zero-two*x*a-two*y*b,den)};
    c.bearing_error=arc_error(box[2],width[2]);
    for (int i=0;i<3;++i) {
        c.foot[i]=(foot[i].low+foot[i].high)/2;
        c.foot_rounding+=std::max(c.foot[i]-foot[i].low,foot[i].high-c.foot[i]);
        c.direction[i]=(direction[i].low+direction[i].high)/2;
        c.direction_rounding+=std::max(c.direction[i]-direction[i].low,direction[i].high-c.direction[i]);
    }
    const std::array<Integer,5> key{kind,box[0].low,box[0].high,box[1].low,box[1].high};
    const auto [position,fresh]=foot_ids.emplace(key,feet.size());
    if (fresh) feet.push_back({c.foot,c.foot_rounding+c.rotation_error});
    c.foot_id=position->second;
    Integer best=-1;
    for (int i=0;i<3;++i) {
        const Integer score=width[i]*(i==2?3:5);
        if (score>best) { best=score; c.split_index=i; }
    }
    cells.push_back(c);
    return int(cells.size())-1;
}

void split(int id) {
    if (cells[id].left>=0) return;
    Box lower=cells[id].box, upper=lower;
    const int k=cells[id].split_index, kind=cells[id].kind;
    const Integer m=(lower[k].low+lower[k].high)/2;
    if (m<=lower[k].low || m>=lower[k].high) throw std::runtime_error("Grid exhausted");
    lower[k].high=m;
    upper[k].low=m;
    const int left=make_cell(lower,kind), right=make_cell(upper,kind);
    cells[id].left=left;
    cells[id].right=right;
}

Integer point_error(const Cell& c, Integer a) {
    return line_scale*c.foot_rounding + std::abs(a)*(c.direction_rounding+c.bearing_error)
        + ceil_root(line_scale*line_scale+a*a)*c.rotation_error;
}

bool closer_points(const Cell& p, const Cell& q, Integer a, Integer b) {
    const Integer room=7653*scale*line_scale/10000-point_error(p,a)-point_error(q,b);
    if (room<=0) return false;
    Wide squared=0;
    for (int i=0;i<3;++i) {
        const Integer v=line_scale*(p.foot[i]-q.foot[i])+a*p.direction[i]-b*q.direction[i];
        squared+=Wide(v)*v;
    }
    return squared<Wide(room)*room;
}

bool incompatible(const Cell& p, const Cell& q) {
    if (closer_points(p,q,0,0)) return true;
    Vector delta;
    for (int i=0;i<3;++i) delta[i]=p.foot[i]-q.foot[i];
    const double unit=double(scale)*scale;
    const double du=dot(delta,p.direction)/unit, dv=dot(delta,q.direction)/unit;
    const double uv=dot(p.direction,q.direction)/unit;
    auto parameter=[](double v){ return std::lround(line_scale*std::clamp(v,-5.,5.)); };
    if (closer_points(p,q,parameter(-du),0) || closer_points(p,q,0,parameter(dv))) return true;
    for (double regularizer : {0.,.04,.25}) {
        const double w=1+regularizer, determinant=w*w-uv*uv;
        if (determinant<1e-10) continue;
        const Integer a=parameter((-w*du+uv*dv)/determinant), b=parameter((w*dv-uv*du)/determinant);
        if (closer_points(p,q,a,b)) return true;
    }
    return false;
}

using Ids=std::array<int,3>;
using Trial=std::array<double,3>;
bool in_small_cap(Ids ids, Trial n) {
    const double length=std::sqrt(n[0]*n[0]+n[1]*n[1]+n[2]*n[2]);
    if (length<.00001) return false;
    Vector pole;
    for (int i=0;i<3;++i) pole[i]=std::lround(scale*n[i]/length);
    const Integer upper_norm=ceil_root(dot(pole,pole));
    if (!upper_norm) return false;
    for (int id:ids) {
        const Foot& f=feet[id];
        if (Wide(25)*dot(pole,f.center)<Wide(upper_norm)*(19*scale+25*f.error)) return false;
    }
    return true;
}

bool impossible_feet(Ids ids) {
    Trial u,v,candidate;
    for (int t=0;t<3;++t) {
        u[t]=double(feet[ids[1]].center[t]-feet[ids[0]].center[t])/scale;
        v[t]=double(feet[ids[2]].center[t]-feet[ids[0]].center[t])/scale;
    }
    for (int t=0;t<3;++t) candidate[t]=u[(t+1)%3]*v[(t+2)%3]-u[(t+2)%3]*v[(t+1)%3];
    if (candidate[2]<0) for (double& value:candidate) value=-value;
    if (in_small_cap(ids,candidate)) return true;
    Vector lower;
    for (int i=0;i<3;++i) {
        const Foot& a=feet[ids[i]], &b=feet[ids[(i+1)%3]];
        for (int t=0;t<3;++t) candidate[t]=double(a.center[t]+b.center[t])/scale;
        if (in_small_cap(ids,candidate)) return true;
        lower[i]=floor_ratio(dot(a.center,b.center)-a.error*ceil_root(dot(b.center,b.center)),scale)-b.error;
    }
    if (200 * *std::min_element(lower.begin(),lower.end())>=51*scale) return true;
    for (int i=0;i<3;++i)
        if (2*lower[i]>=scale && 2*lower[(i+1)%3]>=scale && 20*lower[(i+2)%3]>=3*scale) return true;
    return false;
}

std::unordered_map<std::uint64_t,bool> pairs,triples;
bool excluded_pair(int a,int b) {
    if (a>b) std::swap(a,b);
    const std::uint64_t key=(std::uint64_t(a)<<32)|b;
    auto found=pairs.find(key);
    if (found!=pairs.end()) return found->second;
    const bool result=incompatible(cells[a],cells[b]);
    if (pairs.size()>6000000) pairs.clear();
    pairs.emplace(key,result);
    return result;
}

bool excluded_triple(Ids ids) {
    std::sort(ids.begin(),ids.end());
    if (feet.size()>1000000) throw std::runtime_error("Triple cache index exceeded");
    const std::uint64_t key=(std::uint64_t(ids[0])<<40)|(std::uint64_t(ids[1])<<20)|ids[2];
    auto found=triples.find(key);
    if (found!=triples.end()) return found->second;
    const bool result=impossible_feet(ids);
    triples.emplace(key,result);
    return result;
}

std::uint64_t nodes=0;
int maximum_depth=0;
bool exclude(std::array<int,4> state,int depth) {
    ++nodes;
    maximum_depth=std::max(maximum_depth,depth);
    for (int id:state) if (!cells[id].inside) return true;
    if (cells[state[2]].box[0].low>cells[state[3]].box[0].high) return true;
    for (int i=0;i<4;++i) for (int j=i+1;j<4;++j)
        if (excluded_pair(state[i],state[j])) return true;
    for (int i=0;i<4;++i)
        if (excluded_triple({cells[state[i]].foot_id,cells[state[(i+1)%4]].foot_id,
                             cells[state[(i+2)%4]].foot_id})) return true;
    if (depth>=115) return false;
    const auto score=[](int id){return 3*cells[id].rotation_error+cells[id].bearing_error;};
    int which=0;
    for (int i=1;i<4;++i) if (score(state[i])>score(state[which])) which=i;
    const int id=state[which];
    split(id);
    state[which]=cells[id].left;
    if (!exclude(state,depth+1)) return false;
    state[which]=cells[id].right;
    return exclude(state,depth+1);
}

bool run(int shard) {
    cells.clear(); feet.clear(); foot_ids.clear(); pairs.clear(); triples.clear();
    const Interval zero=point(0), unit{-scale,scale}, disk{-disk_radius,disk_radius};
    const Interval first{-scale+2*scale*shard/shards,-scale+2*scale*(shard+1)/shards};
    const int a=make_cell({zero,zero,first},0), b=make_cell({unit,zero,unit},1);
    const int c=make_cell({disk,disk,unit},2);
    const bool pass=exclude({a,b,c,c},0);
    std::cout<<shard<<' '<<(pass?"excluded":"unresolved")<<' '<<nodes<<' '<<maximum_depth<<std::endl;
    return pass;
}

int main(int argc,char** argv) {
    if (argc==2) {
        int i=std::stoi(argv[1]);
        if (i<0 || i>=shards) return 2;
        return run(i)?0:1;
    }
    if (argc!=1) return 2;
    for (int i=0;i<shards;++i) if (!run(i)) return 1;
}
