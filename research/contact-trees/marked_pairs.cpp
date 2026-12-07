// Exact interval exclusion of triangles and claws of pairs with a common turning neighbor.
// See marked_pairs.md for the physical hypotheses and parameter coverage.
#ifdef NDEBUG
#error "Build this verifier with assertions enabled."
#endif
#include <cstring>
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using ll=int64_t; constexpr ll Q=1LL<<25;
struct I{ll l,h;I(ll a=0):l(a*Q),h(a*Q){} I(ll a,ll b):l(a),h(b){}};
ll fl(ll a,ll b){assert(b>0);return a>=0?a/b:-((-a+b-1)/b);}
ll ce(ll a,ll b){return -fl(-a,b);}
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a){return {-a.h,-a.l};}
I operator-(I a,I b){return a+-b;}
I operator*(I a,I b){
 assert(std::max(-a.l,a.h)<80*Q && std::max(-b.l,b.h)<80*Q);
 auto p=std::minmax({a.l*b.l,a.l*b.h,a.h*b.l,a.h*b.h});
 return {fl(p.first,Q),ce(p.second,Q)};
}
I sq(I a){assert(std::max(-a.l,a.h)<80*Q);ll k=std::max(-a.l,a.h),v=std::max({a.l,-a.h,ll(0)});return {fl(v*v,Q),ce(k*k,Q)};}
I ab(I a){return {std::max({a.l,-a.h,ll(0)}),std::max(-a.l,a.h)};}
ll isqrt(ll k){assert(k>=0);ll s=std::sqrt(double(k));while((s+1)*(s+1)<=k)++s;while(s*s>k)--s;return s;}
I rt(I a){assert(a.h>=0);ll s=isqrt(std::max(ll(0),a.l)*Q),t=isqrt(a.h*Q);return{s,t+(t*t!=a.h*Q)};}
I iv(I a){assert(a.l>0);return{fl(Q*Q,a.h),ce(Q*Q,a.l)};}
bool overlap(I a,I b){return a.l<=b.h&&b.l<=a.h;}
I sub(I a,int i,int n){return {a.l+fl((a.h-a.l)*i,n),a.l+ce((a.h-a.l)*(i+1),n)};}
using V=std::array<I,3>;
V add(V a,V b){return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
V dif(V a,V b){return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
V times(I c,V a){return {a[0]*c,a[1]*c,a[2]*c};}
I dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
I norm(V a){return sq(a[0])+sq(a[1])+sq(a[2]);}
V cross(V a,V b){return {a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]};}
struct Axis{V p,u;};
struct Anchor{V p,u,n,m;};
Anchor anchor(I R,I x,int side,int up){
 // alpha=sin(phi), beta=cos(phi) for a chart on [0,pi/2]; atan half-angle x.
 auto sc=[](ll v){I t(v,v);return I(2)*t*iv(I(1)+sq(t));};
 auto co=[](ll v){I t(v,v);return (I(1)-sq(t))*iv(I(1)+sq(t));};
 I alpha(sc(x.l).l,sc(x.h).h), beta(co(x.h).l,co(x.l).h);
 I r2=sq(R),a2=sq(alpha),delta=a2-r2,rad=r2+a2*delta;
 // rad=(a²-R²/2)²+R²(1-R²/4); equivalent lower bound avoids dependency.
 rad.l=std::max(rad.l,(r2*(I(1)-r2*I(Q/4,Q/4))).l);
 I k=delta*iv(R+rt(rad));
 k.l=std::max(k.l,(-R*I(Q/2,Q/2)).l);k.h=std::min(k.h,(I(1)-R).h);
 I y=rt(I(1)-sq(k));if(side<0)y=-y;if(up<0)beta=-beta;
 V n{k,y,I(0)},u{-alpha*y,alpha*k,beta};
 V p=add(add({I(1),I(0),I(0)},times(R,n)),times(alpha*y,u));
 return {p,u,n,cross(u,p)};
}
using Inv=std::array<I,4>;
struct Pair{Axis out,low; Inv inv;};
V coords(Anchor A,V q){return {dot(A.p,q),dot(A.m,q),dot(A.u,q)};}
// Relative to anchor A, retain B and their shared low axis. The normalized
// contact equation is squared only to avoid a signed common-normal choice.
bool pairpose(Anchor A,Anchor B,Pair& out){
 V N=cross(A.u,B.u);if(!overlap(sq(dot(dif(A.n,B.n),N)),norm(N)))return false;
 out.out={coords(A,B.p),coords(A,B.u)};
 out.low={{A.p[0],A.m[0],A.u[0]},{A.p[2],A.m[2],A.u[2]}};
 out.inv={out.out.p[0],ab(out.out.u[2]),ab(out.out.p[2]),ab(out.out.u[0])};return true;
}
bool close(Axis a,Axis b,I rr){
 V q=dif(a.p,b.p);I h=norm(q);
 if(h.h<rr.l || (h-sq(dot(q,a.u))).h<rr.l || (h-sq(dot(q,b.u))).h<rr.l)return true;
 V n=cross(a.u,b.u);return sq(dot(q,n)).h<(rr*norm(n)).l;
}
bool touches(Axis a,Axis b,I rr){
 V n=cross(a.u,b.u);return overlap(sq(dot(dif(a.p,b.p),n)),rr*norm(n)) && !close(a,b,rr);
}
void flip(Axis &a,int sy){for(int i=1;i<=2;++i)if((sy>>(i-1))&1){a.p[i]=-a.p[i];a.u[i]=-a.u[i];}}
Pair flip(Pair P,int sy){flip(P.out,sy);flip(P.low,sy);return P;}
// Store an outer cover of four relative-pose invariants of every marked pair.
constexpr int bins=32;
uint64_t grid[2*bins][bins][bins];
int pixel(ll c,int s,int limit){return std::clamp<int>(fl((c+s*Q)*bins,Q),0,limit-1);}
bool index_test(Inv z,bool put){
 int l[4],h[4];for(int j=0;j<4;j++){int s=j?0:1,lim=j?bins:2*bins;l[j]=pixel(z[j].l,s,lim);h[j]=pixel(z[j].h,s,lim);}
 uint64_t bits=((1ULL<<(h[3]-l[3]+1))-1)<<l[3];
 for(int i=l[0];i<=h[0];i++)for(int j=l[1];j<=h[1];j++)for(int k=l[2];k<=h[2];k++){
  uint64_t &w=grid[i][j][k]; if(put)w|=bits;else if(w&bits)return true;
 }
 return false;
}
Inv invariant(Axis a,Axis b){return{dot(a.p,b.p),ab(dot(a.u,b.u)),ab(dot(a.u,b.p)),ab(dot(a.p,b.u))};}
struct Cell{I a,b;int s;Pair p;};
std::vector<Cell> bank(I R,int n,bool mark){
 std::vector<Cell> out;std::vector<Anchor>A(n),b(n),c(n);I unit(0,Q);
 for(int i=0;i<n;i++){I z=sub(unit,i,n);A[i]=anchor(R,z,1,1);b[i]=anchor(R,z,-1,1);c[i]=anchor(R,z,-1,-1);}
 for(int s:{1,-1})for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  Pair p;if(!pairpose(A[i],s==1?b[j]:c[j],p))continue;
  if(mark){assert(100*p.inv[0].h<6*Q);assert(100*p.inv[1].l>85*Q);index_test(p.inv,true);}else out.push_back({sub(unit,i,n),sub(unit,j,n),s,p});
 }
 return out;
}
uint64_t nodes=0,bad=0;int maxdep=0;
bool reject(const Pair&a,const Pair&b,I rr){
 if(!touches(a.out,b.out,rr))return true;
 if(close(a.low,b.low,rr)||close(a.out,b.low,rr)||close(a.low,b.out,rr))return true;
 return !index_test(invariant(a.out,b.out),false);
}
// Triangle search: two marked pairs start at the same anchor. Their other
// anchors must be a third marked pair, and the first two lows must be separate.
void search(I R,Cell a,Cell b,int sym,int depth,int limit){
 ++nodes;maxdep=std::max(maxdep,depth);
 if(reject(a.p,flip(b.p,sym),sq(R)))return;
 if(depth>=limit){
  if(bad++==0)std::printf("unresolved %.7f %.7f %.7f %.7f %d %d %d\n",double(a.a.l)/Q,double(a.b.l)/Q,double(b.a.l)/Q,double(b.b.l)/Q,a.s,b.s,sym);
  return;
 }
 I* largest=&a.a;Cell* owner=&a;
 for(auto t:{&a,&b})for(auto v:{&t->a,&t->b})if(v->h-v->l>largest->h-largest->l){largest=v;owner=t;}
 I old=*largest;
 for(int k=0;k<2;k++){*largest=sub(old,k,2);
   if(pairpose(anchor(R,owner->a,1,1),anchor(R,owner->b,-1,owner->s),owner->p))search(R,a,b,sym,depth+1,limit);
 }
}
struct FCell {Cell c;Pair p;int flip;};
bool conflict(const Pair &a,const Pair &b,I rr){
 return close(a.out,b.out,rr)||close(a.low,b.low,rr)||close(a.out,b.low,rr)||close(a.low,b.out,rr);
}
void starsearch(I R,std::array<FCell,3> &cs,int depth,int limit){
 ++nodes;maxdep=std::max(maxdep,depth);I rr=sq(R);
 for(int i=1;i<3;i++)for(int j=0;j<i;j++)if(conflict(cs[i].p,cs[j].p,rr))return;
 if(depth>=limit){bad++;return;}
 int idx=0;bool chooseB=false;ll biggest=0;
 for(int i=0;i<3;i++){
   auto& c=cs[i].c;
   if(c.a.h-c.a.l>biggest){biggest=c.a.h-c.a.l;idx=i;chooseB=false;}
   if(c.b.h-c.b.l>biggest){biggest=c.b.h-c.b.l;idx=i;chooseB=true;}
 }
 auto old=cs[idx];
 for(int k=0;k<2;k++){
   auto &fc=cs[idx];I original=chooseB?old.c.b:old.c.a;
   (chooseB?fc.c.b:fc.c.a)=sub(original,k,2);
   if(pairpose(anchor(R,fc.c.a,1,1),anchor(R,fc.c.b,-1,fc.c.s),fc.c.p)){
    fc.p=flip(fc.c.p,fc.flip);starsearch(R,cs,depth+1,limit);
   }
 }
 cs[idx]=old;
}
struct Totals { uint64_t cells=0; uint64_t deepest=0; uint64_t unresolved=0; };
void accumulate(Totals &sum) {
    sum.cells += nodes; sum.deepest = std::max(sum.deepest,uint64_t(maxdep));
    sum.unresolved += bad; nodes=bad=0; maxdep=0;
}
Totals triangles, claws;
void check_band(int part) {
    constexpr int parts=32;
    I R=sub(I(fl(765*Q,1000),ce(790*Q,1000)),part,parts);
    std::memset(grid,0,sizeof(grid));
    bank(R,256,true);
    auto pair_cells=bank(R,20,false);
    for(const auto &a:pair_cells)for(const auto &b:pair_cells)
        for(int symmetry=0;symmetry<4;symmetry++)search(R,a,b,symmetry,0,24);
    accumulate(triangles);

    auto base=bank(R,40,false);std::vector<FCell> cells;
    for(int symmetry=0;symmetry<4;symmetry++)
        for(const auto &c:base)cells.push_back({c,flip(c.p,symmetry),symmetry});
    const int v=cells.size(),words=(v+63)/64;
    std::vector<std::vector<uint64_t>> adjacent(v,std::vector<uint64_t>(words));
    I rr=sq(R);
    for(int i=0;i<v;i++){
        assert(conflict(cells[i].p,cells[i].p,rr));
        for(int j=0;j<i;j++)if(!conflict(cells[i].p,cells[j].p,rr)){
            adjacent[i][j/64]|=1ULL<<(j%64);adjacent[j][i/64]|=1ULL<<(i%64);
        }
    }
    // Normalize one of the three gadgets by the stabilizer of the root line.
    // Choose one with smallest base cell index, and give it symmetry index zero.
    for(int i=0;i<int(base.size());i++)for(int j=i+1;j<v;j++){
        if(!((adjacent[i][j/64]>>(j%64))&1))continue;
        for(int w=j/64;w<words;w++){
            uint64_t rest=adjacent[i][w]&adjacent[j][w];
            if(w==j/64)rest &= j%64==63?0:(~uint64_t(0)<<(j%64+1));
            while(rest){
                int k=64*w+__builtin_ctzll(rest);rest &= rest-1;
                auto triple=std::array<FCell,3>{cells[i],cells[j],cells[k]};
                starsearch(R,triple,0,24);
            }
        }
    }
    accumulate(claws);
}
int main(int argc,char**argv){
    // An optional zero-based band index supports disjoint parallel replays.
    if(argc>2)return 2;
    int first=0,stop=32;
    if(argc==2){
        char *end;long value=std::strtol(argv[1],&end,10);
        if(*end || value<0 || value>=32)return 2;
        first=int(value); stop=first+1;
    }
    for(int i=first;i<stop;i++)check_band(i);
    std::printf("Bands %d through %d inclusive.\n",first,stop-1);
    for(auto x:{std::pair{"Triangle",triangles},std::pair{"Claw",claws}})
        std::printf("%s: %llu boxes, depth %llu, %llu unresolved.\n",x.first,
                    (unsigned long long)x.second.cells,(unsigned long long)x.second.deepest,
                    (unsigned long long)x.second.unresolved);
    return triangles.unresolved||claws.unresolved;
}
