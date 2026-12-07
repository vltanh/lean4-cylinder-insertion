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
bool admissible(Cell a,Cell g){
 I amin=std::max(I{0},std::abs(a.m)-a.r),gmin=std::max(I{0},std::abs(g.m)-g.r);
 return 200*(trig(gmin).c+2)>=153*Q-200*(trig(870*Q/1000+amin).c+2);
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

int main(){
 constexpr int n=6;
 std::vector<Line> lines;
 for(int i=0;i<n;i++){
  auto a=segment(mpq_class(-15,100),mpq_class(15,100),i,n);
  for(int sign=0;sign<2;sign++){
   mpq_class lo=sign?mpq_class(-1452,1000):mpq_class(1333,1000);
   mpq_class hi=sign?mpq_class(-1333,1000):mpq_class(1452,1000);
   for(int j=0;j<n;j++){
    auto g=segment(lo,hi,j,n);
    if(!admissible(a,g))continue;
    for(int k=0;k<5*n;k++)lines.push_back(build(a,g,segment(0,mpq_class(22,7),k,5*n)));
   }
  }
 }
 int m=lines.size(),words=(m+63)/64;
 std::vector<std::uint64_t> adj(std::size_t(m)*words);
 std::uint64_t edges=0;
 for(int i=0;i<m;i++){
  if(!certify(lines[i],lines[i],0,0))throw std::runtime_error("cell may contain two separated axes");
  for(int j=i+1;j<m;j++)if(!conflict(lines[i],lines[j])){
   adj[i*words+j/64]|=std::uint64_t(1)<<(j%64);edges++;
  }
 }
 for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){
  auto a=adj.data()+i*words,b=adj.data()+j*words;
  if(!(a[j/64]&(std::uint64_t(1)<<(j%64))))continue;
  for(int k=j/64;k<words;k++)if(a[k]&b[k])throw std::runtime_error("candidate triangle");
 }
 std::cout<<"Cells "<<m<<", edges "<<edges<<", triangles 0\n";
}
