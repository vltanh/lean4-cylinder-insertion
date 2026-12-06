#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>
using I=std::int64_t;
using W=__int128_t;
constexpr I Q=I{1}<<26,D=I{1}<<16;
struct Trig{I c,s;};
struct Cell{I m,r;};
struct Vec{
 I x,y,z;
 Vec operator-(Vec b)const{return{x-b.x,y-b.y,z-b.z};}
 Vec operator+(Vec b)const{return{x+b.x,y+b.y,z+b.z};}
 Vec operator*(I t)const{return{x*t,y*t,z*t};}
};
struct Line{Vec p,u;I ep,eu;};
Cell segment(mpq_class lo,mpq_class hi,int i,int n){
 mpq_class l=Q*(lo+(hi-lo)*i/n),h=Q*(lo+(hi-lo)*(i+1)/n);
 mpz_class il,ih;
 mpz_fdiv_q(il.get_mpz_t(),l.get_num_mpz_t(),l.get_den_mpz_t());
 mpz_cdiv_q(ih.get_mpz_t(),h.get_num_mpz_t(),h.get_den_mpz_t());
 I low=il.get_si(),high=ih.get_si(),m=(low+high)/2;
 return {m,std::max(m-low,high-m)};
}
I mul(I x,I y){return x*y/Q;}
I ceilProduct(I x,I y){return (x*y+Q-1)/Q;}
Trig trig(I i){
 static std::map<I,Trig> table;auto it=table.find(i);
 if(it!=table.end())return it->second;
 if(std::abs(i)>4*Q)throw std::runtime_error("Taylor domain");
 mpq_class x(i,Q),t(1),c(1),s(0);
 for(int k=1;k<=32;++k){
  t=t*x/k;
  switch(k%4){case 0:c+=t;break;case 1:s+=t;break;case 2:c-=t;break;case 3:s-=t;break;}
 }
 auto round=[](mpq_class q){q*=Q;mpz_class z=q.get_num()/q.get_den();return z.get_si();};
 return table[i]={round(c),round(s)};
}
Line build(Cell a,Cell g,Cell b){
 Trig A=trig(a.m),G=trig(g.m),B=trig(b.m);
 I h=mul(G.s,B.c);
 Vec p={mul(A.c,G.c)-mul(A.s,h),mul(A.s,G.c)+mul(A.c,h),-mul(G.s,B.s)};
 Vec u={-mul(A.s,B.s),mul(A.c,B.s),B.c};
 // Lipschitz widths for varying first azimuth, then tilt, then phase.
 // Midpoint component rounding contributes at most 32/Q in Euclidean norm.
 I ep=a.r+g.r+ceilProduct(b.r,std::min(Q,std::abs(G.s)+2))+32;
 return {p,u,ep,b.r+a.r+32};
}
bool certify(const Line& a,const Line& b,double s,double t){
 if(!(std::abs(s)<64&&std::abs(t)<64))return false;
 I S=std::llround(s*D),T=std::llround(t*D);
 I rhs=153*Q*D/200-(a.ep+b.ep)*D-a.eu*std::abs(S)-b.eu*std::abs(T);
 if(rhs<=0)return false;
 Vec v=(a.p-b.p)*D+a.u*S-b.u*T;
 return W(v.x)*v.x+W(v.y)*v.y+W(v.z)*v.z < W(rhs)*rhs;
}
double dot(Vec a,Vec b){return (double(a.x)*b.x+double(a.y)*b.y+double(a.z)*b.z)/(double(Q)*Q);}
bool conflict(const Line&a,const Line&b){
 if(certify(a,b,0,0))return true;
 Vec delta=a.p-b.p;double k=dot(a.u,b.u),s=dot(delta,a.u),t=dot(delta,b.u);
 if(certify(a,b,-s,0)||certify(a,b,0,t))return true;
 for(double regularizer:{0.,.01,.1,.45,1.}){
  double h=1+regularizer,det=h*h-k*k;
  if(det>1e-12&&certify(a,b,(k*t-h*s)/det,(h*t-k*s)/det))return true;
 }
 return false;
}

// a is horizontal-normal azimuth, g is tangency phase, b is axis tilt.
struct Pose{Cell a,g,b;};
using Bits=std::vector<std::uint64_t>;
struct Group {Cell a,t;std::array<Line,5> ls;};
struct Entry {Pose q;Line l;Bits am,cm;};
Cell plus(Cell a,Cell b){return {a.m+b.m,a.r+b.r};}
Line horizontal(Cell a,Cell t,int side){
 auto A=trig(a.m),T=trig(t.m);
 return {{mul(A.c,T.s),mul(A.s,T.s),side*T.c},{-A.s,A.c,0},a.r+t.r+12,a.r+4};
}
Line middle(Cell t,int side){
 auto T=trig(t.m);return {{side*T.c,0,T.s},{0,Q,0},t.r+4,0};
}
std::vector<Group> groups(int n,int nc,int side){
 std::vector<Group> ret;
 const mpq_class lim=side<0?mpq_class(14,100):mpq_class(217,1000);
 for(int ia=0;ia<n;ia++)for(int it=0;it<nc;it++){
  auto a=segment(0,mpq_class(22,7),ia,n),t=segment(-lim,lim,it,nc);
  Group g={a,t,{}};
  for(int i=0;i<5;i++){
   // Every occupied arc contains these five displacements (in radians) about its center.
   // Use offsets just inside the exact endpoint radians.
   mpq_class base=mpq_class(i-2)*(side<0?mpq_class(39269,100000):mpq_class(19634,100000));
   g.ls[i]=horizontal(a,plus(t,segment(base,base,0,1)),side);
  }
  ret.push_back(g);
 }
 return ret;
}
Bits options(Line l,const std::vector<Group>& groups){
 Bits mask((groups.size()+63)/64);
 for(unsigned i=0;i<groups.size();i++){
 bool ok=true;for(int k:{4,0,2,1,3})if(conflict(l,groups[i].ls[k])){ok=false;break;}
 if(ok)mask[i/64]|=std::uint64_t{1}<<(i%64);
 }
 return mask;
}
bool empty(const Bits& a){return std::none_of(a.begin(),a.end(),[](auto x){return x;});}
bool intersect(const Bits&a,const Bits&b){for(unsigned i=0;i<a.size();i++)if(a[i]&b[i])return true;return false;}

// Two outsider poses, two meridian azimuth/offset pairs, two middle angles.
using State=std::array<Cell,12>;
unsigned long long adaptive=0;int high=0;
Group group_frame(Cell a,Cell t,int side){
 Group g={a,t,{}};
 for(int i=0;i<5;i++){
  // These rational offsets lie strictly inside the mandatory occupied arc.
  I offset=(side<0?39269:19634)*Q/100000; I k=i-2;
  g.ls[i]=horizontal(a,plus(t,{k*offset,0}),side);
 }return g;
}
bool covered(State s,int depth){
 adaptive++;high=std::max(high,depth);
 auto u=build(s[0],s[1],s[2]),v=build(s[3],s[4],s[5]);
 if(conflict(u,v))return true;
 // Extreme anchor heights bound the possible middle angles.
 I ma=std::max(I(0),std::abs(s[7].m)-s[7].r),mc=std::max(I(0),std::abs(s[9].m)-s[9].r);
 I ba=trig((78539*Q)/100000+ma).c+2,bc=trig((39269*Q)/100000+mc).c+2;
 for(int l:{10,11}){
  I lo=trig(s[l].m-s[l].r).s-2,hi=trig(s[l].m+s[l].r).s+2;
  if(200*(hi+ba)<153*Q||200*(bc-lo)<153*Q)return true;
  Line b=middle(s[l],l==10?1:-1);if(conflict(u,b)||conflict(v,b))return true;
 }
 for(int l:{6,8}){
  auto g=group_frame(s[l],s[l+1],l==6?-1:1);
  for(int k:{0,4,2,1,3})if(conflict(g.ls[k],u)||conflict(g.ls[k],v))return true;
 }
 if(depth>=56)return false;
 // Bisect one longest interval; the closed children cover their parent.
 int k=0;for(int i=1;i<12;i++)if(s[i].r>s[k].r)k=i;
 Cell old=s[k];I h=(old.r+1)/2;
 s[k]={old.m-old.r+h,h};if(!covered(s,depth+1))return false;
 s[k]={old.m+old.r-h,h};return covered(s,depth+1);
}
std::vector<int> both(const Bits& a,const Bits& b){
 std::vector<int> out;for(unsigned i=0;i<a.size();i++){auto bits=a[i]&b[i];while(bits){
 out.push_back(64*i+__builtin_ctzll(bits));bits&=bits-1;}}return out;
}
int main(int argc,char**argv){
 int n=argc>1?atoi(argv[1]):64,na=argc>2?atoi(argv[2]):80,nc=argc>3?atoi(argv[3]):8;
 auto A=groups(na,nc,-1),C=groups(na,nc,1);
 auto m=segment(mpq_class(57,1000),mpq_class(161,1000),0,1);
 Line mp=middle(m,1),mn=middle(m,-1);
 std::vector<Entry> nodes;
 for(int i=0;i<2*n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){
  Pose q={segment(mpq_class(-22,7),mpq_class(22,7),i,2*n),segment(mpq_class(-11,7),mpq_class(11,7),j,n),segment(0,mpq_class(22,7),k,n)};
  Line l=build(q.a,q.g,q.b);
  if(!certify(l,l,0,0))throw std::runtime_error("cell diameter");
  if(conflict(l,mp)||conflict(l,mn))continue;
  auto am=options(l,A);if(empty(am))continue;
  auto cm=options(l,C);if(empty(cm))continue;
  nodes.push_back({q,l,am,cm});
 }
 std::cout<<"poses "<<nodes.size()<<std::endl;
 long long pairs=0,combinations=0;
 for(unsigned i=0;i<nodes.size();i++)for(unsigned j=0;j<i;j++){
 auto &u=nodes[i],&v=nodes[j];
 if(!intersect(u.am,v.am)||!intersect(u.cm,v.cm)||conflict(u.l,v.l))continue;
 pairs++;
 for(int ia:both(u.am,v.am))for(int ic:both(u.cm,v.cm)){
  combinations++;
  State s={u.q.a,u.q.g,u.q.b,v.q.a,v.q.g,v.q.b,A[ia].a,A[ia].t,C[ic].a,C[ic].t,m,m};
  if(!covered(s,0)){
   std::cerr<<"unresolved "<<i<<" "<<j<<" "<<ia<<" "<<ic<<" "<<combinations<<" "<<adaptive<<std::endl;
   for(auto c:s)std::cerr<<c.m/double(Q)<<","<<c.r/double(Q)<<" ";std::cerr<<std::endl;return 2;}
 }
 if(pairs%5000==0)std::cout<<pairs<<" "<<combinations<<" "<<adaptive<<" "<<high<<std::endl;
 }
 std::cout<<"pairs "<<pairs<<" tuples "<<combinations<<" boxes "<<adaptive<<" depth "<<high<<std::endl;
}
