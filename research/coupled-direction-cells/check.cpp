#include "../cyclic-doublets/trig_bounds.hpp"
#include <array>
#include <iostream>
#include <string>
#include <vector>

namespace {
constexpr int max_groups = 6, max_feet = 9;
int n, feet, budget, nodes;
int first[max_groups+1], types[max_groups], floor_width[max_groups];
int outer[max_groups][max_groups], bit[max_groups][max_groups];
int determinant[max_groups][max_groups][max_groups];
int fold[max_groups][max_groups], rank_on_star[max_groups][max_groups];
int order[max_groups][max_groups];

struct Frame {
    Interval ray[max_groups][max_groups];
    Interval phase[max_feet];
};

struct FaceAngle {
    int vertex, lower_ray, upper_ray;
    bool supplement;
};
struct Tetrahedron {FaceAngle angle[4][4];};
std::vector<Tetrahedron> tetrahedra;

Interval angle_range(const Frame& box, FaceAngle a) {
    auto gap=sub(box.ray[a.vertex][a.upper_ray],box.ray[a.vertex][a.lower_ray]);
    return a.supplement ? sub(point(half),gap) : gap;
}

bool restrict_angle(Frame& box, FaceAngle a, Interval value) {
    if(a.supplement) value=sub(point(half),value);
    auto& x=box.ray[a.vertex][a.lower_ray];
    auto& y=box.ray[a.vertex][a.upper_ray];
    return restrict_to(y,add(x,value)) && restrict_to(x,sub(y,value));
}

constexpr int cycles[][4]={{0,1,2,-1},{0,1,3,-1},{0,2,3,-1},{1,2,3,-1},
                            {0,1,2,3},{0,1,3,2},{0,2,1,3}};

bool check_tetrahedron(Frame& box, const Tetrahedron& tetra) {
    Interval angles[4][4], sines[4][4];
    for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) {
        auto a=angle_range(box,tetra.angle[i][j]);
        if(!restrict_to(a,{0,half})) return false;
        angles[i][j]=a;
        sines[i][j]=cos_range(sub(point(half/2),a));
    }
    for(int vertex=0;vertex<4;vertex++) {
        int incident[3], count=0;
        for(int j=0;j<4;j++) if(j!=vertex) incident[count++]=j;
        for(int k=0;k<3;k++) {
            auto u=angles[incident[(k+1)%3]][vertex];
            auto v=angles[incident[(k+2)%3]][vertex];
            Interval allowed{max({0,u.lo-v.hi,v.lo-u.hi}),min({half,u.hi+v.hi,turn-u.lo-v.lo})};
            if(!restrict_angle(box,tetra.angle[incident[k]][vertex],allowed)) return false;
        }
    }
    for(const auto& cycle:cycles) {
        Wide lower=1,upper=1,reverse_lower=1,reverse_upper=1;
        int length=cycle[3]<0?3:4;
        for(int k=0;k<length;k++) {
            int i=cycle[k],j=cycle[(k+1)%length];
            auto forward=sines[i][j], reverse=sines[j][i];
            lower*=max(forward.lo,0); upper*=forward.hi;
            reverse_lower*=max(reverse.lo,0); reverse_upper*=reverse.hi;
        }
        if(lower>reverse_upper || reverse_lower>upper) return false;
    }
    return true;
}

// Intersect x-y-offset with all translates of [lo,hi] that can meet its range.
bool circular_difference(Interval& x, Interval& y, int offset, int lo, int hi) {
    auto delta=sub(sub(x,y),point(offset));
    Interval possible{4*turn,-4*turn};
    for(int k=-3;k<=3;k++) {
        int left=max(delta.lo,turn*k+lo), right=min(delta.hi,turn*k+hi);
        if(left<=right) {
            possible.lo=min(possible.lo,left+offset);
            possible.hi=max(possible.hi,right+offset);
        }
    }
    return possible.lo<=possible.hi && restrict_to(x,add(y,possible)) && restrict_to(y,sub(x,possible));
}

bool restrict_projection(Frame& box, int i, int j, int p, int lower, bool positive) {
    if(lower>scale) return false;
    if(lower<=-scale) return true;
    int width=radius[scale+lower];
    int offset=(fold[i][j]^int(!positive))*half;
    return circular_difference(box.phase[p],box.ray[i][j],offset,-width,width);
}

bool admissible(Frame& box) {
    for(int iteration=0;iteration<3;iteration++) {
        for(int i=0;i<n;i++) {
            for(int k=0;k<n-2;k++) {
                auto& x=box.ray[i][order[i][k]];
                auto& y=box.ray[i][order[i][k+1]];
                if(x.lo>y.hi) return false;
                x.hi=min(x.hi,y.hi); y.lo=max(y.lo,x.lo);
            }
            if(types[i]!=3 && !circular_difference(box.phase[first[i]],box.phase[first[i]+1],
                                                    0,floor_width[i],turn-floor_width[i])) return false;
        }
        Interval projections[max_feet][max_groups];
        for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(i!=j) {
            auto ray=add(box.ray[i][j],point(half*fold[i][j]));
            for(int p=first[i];p<first[i+1];p++)
                projections[p][j]=cos_range(sub(box.phase[p],ray));
        }
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
            int splitter=outer[i][j];
            for(int p=first[i];p<first[i+1];p++) for(int q=first[j];q<first[j+1];q++) {
                int flip=splitter==i?p-first[i]:splitter==j?q-first[j]:0;
                bool positive=!(bit[i][j]^flip);
                int u=positive?projections[q][i].hi:-projections[q][i].lo;
                int v=positive?projections[p][j].hi:-projections[p][j].lo;
                // Both opposite endpoints occur with the same sign unless they split.
                if(splitter!=j) u=min(u,at_cos[floor_width[j]/2].hi);
                if(splitter!=i) v=min(v,at_cos[floor_width[i]/2].hi);
                if(!restrict_projection(box,i,j,p,clearance-u,positive) ||
                   !restrict_projection(box,j,i,q,clearance-v,positive)) return false;
            }
        }
        for(const auto& tetra:tetrahedra) if(!check_tetrahedron(box,tetra)) return false;
    }
    return true;
}

bool exclude(Frame box) {
    if(++nodes>=budget) return false;
    if(!admissible(box)) return true;
    Interval* chosen=nullptr;
    int width=0;
    auto consider=[&](Interval& x) {
        if(x.hi-x.lo>width) {width=x.hi-x.lo; chosen=&x;}
    };
    for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(i!=j) consider(box.ray[i][j]);
    for(int p=0;p<feet;p++) consider(box.phase[p]);
    if(width<=1) return false;
    int hi=chosen->hi, midpoint=(hi+chosen->lo)/2;
    chosen->hi=midpoint;
    if(!exclude(box)) return false;
    chosen->lo=midpoint; chosen->hi=hi;
    return exclude(box);
}

void read_shape(const std::string& shape, int word) {
    auto delimiter=shape.find('-');
    if(delimiter<4 || delimiter>max_groups) throw std::invalid_argument("invalid group count");
    n=static_cast<int>(delimiter);
    if(shape.size()!=delimiter+1+n*(n-1)/2 || word<0 || word>=(1<<(n*(n-1)*(n-2)/6)))
        throw std::invalid_argument("invalid word or shape length");
    constexpr int widths[]={45*unit,99*unit,152*unit,0};
    for(int i=0;i<n;i++) {
        types[i]=shape[i]-'0';
        if(types[i]<0 || types[i]>3) throw std::invalid_argument("invalid group type");
        floor_width[i]=widths[types[i]];
        first[i+1]=first[i]+1+(types[i]!=3);
    }
    feet=first[n];
    if(feet>max_feet) throw std::invalid_argument("too many endpoints");
    int e=n+1;
    for(int i=0;i<n;i++) for(int j=i+1;j<n;j++) {
        int edge=shape[e++]-'0';
        if(edge<0 || edge>5) throw std::invalid_argument("invalid edge tag");
        bit[i][j]=bit[j][i]=edge%2;
        int splitter=edge<2?-1:edge<4?i:j;
        if(splitter>=0 && types[splitter]==3) throw std::invalid_argument("singleton splitter");
        outer[i][j]=outer[j][i]=splitter;
    }
    int kbit=0;
    for(int k=2;k<n;k++) for(int j=1;j<k;j++) for(int i=0;i<j;i++) {
        int sign=(word>>kbit++)&1;
        determinant[i][j][k]=determinant[j][k][i]=determinant[k][i][j]=sign;
        determinant[j][i][k]=determinant[k][j][i]=determinant[i][k][j]=sign^1;
    }
}

bool initialize_star(std::vector<Frame>& roots,int i) {
    std::vector<std::pair<int,int>> neighbors;
    for(int j=0;j<n;j++) if(i!=j) {
        int priority=outer[i][j]==j?-1000:outer[i][j]==i?-500:-floor_width[j]/unit;
        neighbors.push_back({priority,j});
    }
    std::sort(neighbors.begin(),neighbors.end());
    int reference=neighbors.front().second;
    for(auto [priority,j]:neighbors) if(j!=reference) fold[i][j]=determinant[i][reference][j];
    // Sort by the number of predecessors. A physical star has a strict total order.
    std::vector<bool> occupied(n-1);
    for(auto [priority,j]:neighbors) {
        int index=0;
        if(j!=reference) {
            index=1;
            for(auto [other_priority,k]:neighbors) if(k!=reference && k!=j &&
                !(determinant[i][k][j]^fold[i][k]^fold[i][j])) ++index;
        }
        if(occupied[index]) return false;
        occupied[index]=true; order[i][index]=j; rank_on_star[i][j]=index;
    }
    for(auto& root:roots) {
        for(int j=0;j<n;j++) if(i!=j) root.ray[i][j]={0,half};
        root.ray[i][reference]=point(0);
    }
    int splitter=outer[i][reference];
    if(splitter==reference) {
        int limit=0;
        while(limit+1<half/2 && at_cos[limit+1].lo>scale-clearance) ++limit;
        int required=-1;
        for(auto [priority,j]:neighbors) if(outer[i][j]==i) {
            required=bit[i][j]^fold[i][j]; break;
        }
        std::vector<Frame> alternatives;
        for(auto root:roots) for(int side=0;side<2;side++) {
            if(required>=0 && side!=required) continue;
            for(int p=first[i];p<first[i+1];p++) {
                int lower=side^(p-first[i]);
                root.phase[p]=lower?Interval{half+limit,turn-limit}:Interval{limit,half-limit};
            }
            alternatives.push_back(root);
        }
        roots.swap(alternatives);
    } else {
        int lower=splitter==i?2*clearance-scale:clearance-at_cos[floor_width[reference]/2].hi;
        int width=radius[scale+lower];
        for(auto& root:roots) for(int p=first[i];p<first[i+1];p++) {
            int center=(bit[i][reference]^(splitter==i?p-first[i]:0))*half;
            root.phase[p]={center-width,center+width};
        }
    }
    return true;
}

void initialize_tetrahedra() {
    for(int mask=0;mask<(1<<n);mask++) if(__builtin_popcount(static_cast<unsigned>(mask))==4) {
        int group[4],cofactor[4],count=0;
        for(int i=0;i<n;i++) if((mask>>i)&1) group[count++]=i;
        for(int i=0;i<4;i++) {
            int other[3],col=0;
            for(int j=0;j<4;j++) if(j!=i) other[col++]=group[j];
            cofactor[i]=(i&1)^determinant[other[0]][other[1]][other[2]];
        }
        Tetrahedron tetra{};
        for(int i=0;i<4;i++) for(int j=0;j<4;j++) if(i!=j) {
            int other[2],col=0;
            for(int k=0;k<4;k++) if(k!=i && k!=j) other[col++]=k;
            int v=group[i],a=group[other[0]],b=group[other[1]];
            bool supplement=1^fold[v][a]^fold[v][b]^cofactor[other[0]]^cofactor[other[1]];
            if(rank_on_star[v][a]>rank_on_star[v][b]) std::swap(a,b);
            tetra.angle[i][j]={v,a,b,supplement};
        }
        tetrahedra.push_back(tetra);
    }
}
} // namespace

int main(int argc,char** argv) {
    if(argc!=4) return 2;
    int word=std::stoi(argv[2]); budget=std::stoi(argv[3]);
    if(budget<=0) return 2;
    read_shape(argv[1],word); init_tables();
    std::vector<Frame> roots(1);
    for(int i=0;i<n;i++) if(!initialize_star(roots,i)) {
        std::cout<<"Inconsistent circular order\n"; return 0;
    }
    initialize_tetrahedra();
    for(auto root:roots) if(!exclude(root)) {
        std::cout<<"Unresolved "<<argv[1]<<' '<<word<<" at "<<nodes<<" boxes\n"; return 1;
    }
    std::cout<<"Excluded "<<argv[1]<<' '<<word<<" in "<<nodes<<" boxes\n";
}
