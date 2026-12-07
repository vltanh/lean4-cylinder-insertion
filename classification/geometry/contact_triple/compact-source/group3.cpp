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
bool admissible(Cell a,Cell g,bool single){
 // Both angle intervals lie in (-pi/2,pi/2) and are tested using monotonicity.
 I amin=std::max(I{0},std::abs(a.m)-a.r),gmin=std::max(I{0},std::abs(g.m)-g.r);
 I maxY=trig(gmin).c+2;
 if(single)return 200*maxY>=153*Q+200*(trig(amin).s-2);
 // 157/200 < pi/4. Replacing pi/4 by it weakens the necessary constraint.
 return 200*maxY>=153*Q-200*(trig(157*Q/200+amin).c+2);
}
Line build(Cell a,Cell g,Cell b){
 Trig A=trig(a.m),G=trig(g.m),B=trig(b.m);
 I h=mul(G.s,B.c);
 Vec p={mul(A.c,G.c)-mul(A.s,h),mul(A.s,G.c)+mul(A.c,h),-mul(G.s,B.s)};
 Vec u={-mul(A.s,B.s),mul(A.c,B.s),B.c};
 // Lipschitz widths for varying first azimuth, then tilt, then phase.
 // Midpoint component rounding contributes at most 32/Q in Euclidean norm.
 I sm=std::max(I{0},std::abs(G.s)-2),bm=std::max(I{0},std::abs(B.s)-2);
 I z=mul(sm,bm);
 I square=Q*Q-z*z,root=I(std::sqrt(double(square)));
 while(root*root<square)++root;
 I ep=ceilProduct(a.r,root)+g.r+ceilProduct(b.r,std::min(Q,std::abs(G.s)+2))+32;
 return {p,u,ep,b.r+ceilProduct(a.r,std::min(Q,std::abs(B.s)+2))+32};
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

#include <fstream>
#include <functional>
#include <unordered_map>
#include <random>
#include <unordered_set>
#include <sstream>
#include <immintrin.h>
#include <omp.h>
#include <set>
#include <cstdio>
#include <string>
using namespace std;
// In units of 1/Q, abs(PiQ - Q*pi) < 1, by 3.14159265358979 < pi < 3.14159265358980.
constexpr I PiQ=210828714;
I angle(int m,int n){return (I(m)*PiQ)/n;}
Cell arc(int m,int n,int denom_width){return {angle(m,n),3+PiQ/denom_width};}
I wideceil(W t){return I((t+Q-1)/Q);}
struct Interval{
 I c,r;
 Interval operator+(Interval b)const{return {c+b.c,r+b.r};}
 Interval operator-(Interval b)const{return {c-b.c,r+b.r};}
 Interval operator*(Interval b)const{return {mul(c,b.c),wideceil(W(std::abs(c))*b.r+W(std::abs(b.c))*r+W(r)*b.r)+1};}
 I lowabs()const{return std::max(I(0),std::abs(c)-r);}
 I highabs()const{return std::abs(c)+r;}
};
struct SI{Interval c,s;};
SI range(Cell t){
 auto v=trig(t.m);I r=t.r;
 I ec=2+wideceil(W(std::abs(v.s)+2)*r+(W(r)*r+1)/2);
 I es=2+wideceil(W(std::abs(v.c)+2)*r+(W(r)*r+1)/2);
 return {{v.c,std::min(2*Q+2,ec)},{v.s,std::min(2*Q+2,es)}};
}
struct Grid{
 vector<SI> rbounds,gbounds,abounds;


 int na,ng,nb,K,qa;
 static constexpr int F=64,H=8;
 struct Bound{I l,h;};
 vector<Bound> proj,yr;
 vector<Line> relative,vertex,global,n0,nn;
 static constexpr int R=96;
 struct Position{I l,h;};
 vector<Position> heights;
 unordered_map<int,vector<pair<int,int>>> normals;
 vector<array<int,8>> indices;
 unordered_map<size_t,vector<uint64_t>> blocks;
 I curve_rot,curve_phase;
 struct UV{Vec u,m;};
 vector<array<UV,9>> plane;
 vector<array<UV,27>*> rotated;
 set<int> coarse;bool restrict_core=false;
 vector<UV> center;
 array<Trig,3> hull(Cell a){
  Trig mid=trig(a.m);I scale=Q+ceilProduct(a.r,a.r);
  return {trig(a.m-a.r), {mul(mid.c,scale),mul(mid.s,scale)}, trig(a.m+a.r)};
 }
 UV get(Trig A,Trig G,Trig B){
  I L=mul(G.c,B.c);
  return {{-mul(A.s,B.s),mul(A.c,B.s),B.c},
   {mul(A.c,G.s)+mul(A.s,L),mul(A.s,G.s)-mul(A.c,L),mul(G.c,B.s)}};
 }
 vector<uint64_t> anchor;
 Grid(int n,int q):na(n),ng(n/2),nb(n/4),K(ng*nb),qa(q){
  for(int b=0;b<nb;++b)rbounds.push_back(range(arc(2*b+1,2*nb,2*nb)));
  for(int g=0;g<ng;++g)gbounds.push_back(range(arc(2*g+1-ng,2*ng,2*ng)));
  for(int a=0;a<na;++a)abounds.push_back(range(arc(2*(a>na/2?a-na:a),na,na/2)));
  vector<Line> lines;
  for(int a=0;a<na;++a)for(int g=0;g<ng;++g)for(int b=0;b<nb;++b){
   int aa=(a>na/2?a-na:a);
   lines.push_back(build(arc(2*aa,na,na),arc(2*g+1-ng,2*ng,2*ng),arc(2*b+1,2*nb,2*nb)));
  }

  for(int i=0;i<K;++i)if(!certify(lines[i],lines[i],0,0))throw runtime_error("nonconflicting cell");
  relative=move(lines);
  I ra=3+PiQ/na,rb=3+PiQ/(2*nb),rg=3+PiQ/(2*ng);
  curve_rot=(ra*ra+rb*rb+2*Q-1)/(2*Q)+100;
  curve_phase=(rg*rg+2*Q-1)/(2*Q);
  for(int a=0;a<na;++a)for(int g=0;g<=ng;++g)for(int b=0;b<=nb;++b){
   int ang=2*a+1;if(ang>na)ang-=2*na;
   vertex.push_back(build({angle(ang,na),0},{angle(2*g-ng,2*ng),0},{angle(b,nb),0}));
  }
  for(int a=0;a<na;++a)for(int g=0;g<ng;++g)for(int b=0;b<nb;++b){
   array<int,8> ids;
   for(int h=0;h<8;++h){int az=(a+na-1+((h>>2)&1))%na;int gg=g+((h>>1)&1),bb=b+(h&1);
    ids[h]=(az*(ng+1)+gg)*(nb+1)+bb;}
   indices.push_back(ids);
  }
  for(int g=0;g<ng;++g)for(int b=0;b<nb;++b){
   Cell G=arc(2*g+1-ng,2*ng,2*ng),B=arc(2*b+1,2*nb,2*nb);
   auto gs=hull(G),bs=hull(B);array<UV,9> p;int k=0;
   for(auto T:gs)for(auto V:bs)p[k++]=get({Q,0},T,V);
   plane.push_back(p);
  }
  for(int a=0;a<na;++a)for(int g=0;g<ng;++g)for(int b=0;b<nb;++b){
   int ay=(a>na/2?a-na:a);Cell A=arc(2*ay,na,na/2);
   Cell G=arc(2*g+1-ng,2*ng,2*ng),B=arc(2*b+1,2*nb,2*nb);
   center.push_back(get(trig(A.m),trig(G.m),trig(B.m)));
   rotated.push_back(nullptr);
  }
  for(int a=0;a<na;++a)for(int i=0;i<K;++i){
   int n=2*a+1;if(n>na)n-=2*na;int g=i/nb,b=i%nb;
   global.push_back(build(arc(n,na,na),arc(2*g+1-ng,2*ng,2*ng),arc(2*b+1,2*nb,2*nb)));
  }
  for(int g=0;g<2*ng;++g)for(int p=0;p<R;++p){
   int den=2*ng*R,num=(2*g+1-ng)*R-(2*p+1)*2*ng;
   while(num>den)num-=2*den;while(num< -den)num+=2*den;
   Cell T={angle(num,den),6+PiQ/(2*ng)+PiQ/R};Trig v=trig(T.m);
   I e=2+ceilProduct(T.r,min(Q,abs(v.s)+T.r+2));heights.push_back({200*(v.c-e),200*(v.c+e)});
  }
  for(int b=0;b<nb;++b)for(int p=0;p<R;++p){int v=2*p+1;if(v>R)v-=2*R;
   n0.push_back(build({0,0},arc(v,R,R),arc(2*b+1,2*nb,2*nb)));}
  for(int delta=-na/2;delta<=na/2;++delta)for(int b=0;b<nb;++b)for(int p=0;p<R;++p){int v=2*p+1;if(v>R)v-=2*R;
   nn.push_back(build(arc(2*delta,na,na/2),arc(v,R,R),arc(2*b+1,2*nb,2*nb)));}
  for(int g=0;g<ng;++g){
   Cell G=arc(2*g+1-ng,2*ng,2*ng);
   yr.push_back({200*(trig(abs(G.m)+G.r).c-2),200*(trig(max(I{0},abs(G.m)-G.r)).c+2)});
  }
  proj.resize(na*H*qa*F);
  for(int a=0;a<na*H;++a)for(int t=0;t<qa;++t)for(int f=0;f<F;++f){
   int den=qa*F*na*H;
   int num=(t==0||t==4||t==8?2*t*F:2*t*F+2*f+1-F)*na*H-(2*a+1)*qa*F;
   if(num>den)num-=2*den;if(num< -den)num+=2*den;
   Cell T={angle(num,den),5+PiQ/(na*H)+(t==0||t==4||t==8?0:PiQ/(qa*F)+1)};
   Trig ct=trig(T.m);I et=2+ceilProduct(T.r,min(Q,abs(ct.s)+2+T.r));
   proj[(a*qa+t)*F+f]={200*(ct.c-et),200*(ct.c+et)};
  }
  anchor.resize(na*ng);
  for(int a=0;a<na;++a)for(int g=0;g<ng;++g){
   Cell G=arc(2*g+1-ng,2*ng,2*ng);
   Trig gt=trig(G.m);
   I eg=2+ceilProduct(G.r,min(Q,abs(gt.s)+2+G.r));
   for(int t=0;t<qa;++t){
    int denom=qa*na,num=2*t*na-(2*a+1)*qa;
    if(num>denom)num-=2*denom;
    if(num< -denom)num+=2*denom;
    Cell T={angle(num,denom),5+PiQ/na+(t?PiQ/qa+1:0)};
    Trig ct=trig(T.m);
    I et=2+ceilProduct(T.r,min(Q,abs(ct.s)+2+T.r));
    if(200*(abs(ct.c-gt.c)+et+eg)>=153*Q)anchor[a*ng+g]|=uint64_t(1)<<t;
   }
  }
 }
 bool decisive(int i,int j,double s,double t)const{
  if(!(abs(s)<64&&abs(t)<64))return false;
  I S=llround(s*D),T=llround(t*D);
  I rhs=153*Q*D/200-curve_rot*(2*D+abs(S)+abs(T))-2*curve_phase*D;
  if(rhs<=0)return false;
  W rr=W(rhs)*rhs;
  auto sq=[](Vec v){return W(v.x)*v.x+W(v.y)*v.y+W(v.z)*v.z;};
  Vec center=(relative[i].p-relative[j].p)*D+relative[i].u*S-relative[j].u*T;
  if(sq(center)>=rr)return false;
  array<Vec,8> points;
  int k=0;for(int id:indices[j]){const auto& v=vertex[id];points[k++]=v.p*D+v.u*T;}
  for(int id:indices[i]){const auto& v=vertex[id];Vec pt=v.p*D+v.u*S;
   for(Vec q:points)if(sq(pt-q)>=rr)return false;}
  return true;
 }
 // (cos(t),sin(t)) on a short interval lies in the triangle formed by the
 // arc endpoints and (1+r*r) times its midpoint vector. The Pluecker scalar
 // and direction dot product are jointly multi-affine in the five trig pairs.
 bool plucker(int i,int j){
  auto dp=[](Vec a,Vec b){return a.x*b.x+a.y*b.y+a.z*b.z;};
  auto safe=[&](UV a,UV b){I h=abs(dp(a.u,b.m)+dp(b.u,a.m))+600*Q,k=abs(dp(a.u,b.u))+600*Q;
   W H=W(200)*h,K=W(153)*k,T=W(153)*Q*Q;return H*H+K*K<T*T;};
  if(!safe(center[i],center[j]))return false;
  if(!rotated[j]){
   int a=j/K,g=(j/nb)%ng,b=j%nb,ay=(a>na/2?a-na:a);Cell A=arc(2*ay,na,na/2);
   Cell G=arc(2*g+1-ng,2*ng,2*ng),B=arc(2*b+1,2*nb,2*nb);
   auto as=hull(A),gs=hull(G),bs=hull(B);auto p=new array<UV,27>;int k=0;
   for(auto R:as)for(auto T:gs)for(auto V:bs)(*p)[k++]=get(R,T,V);rotated[j]=p;
  }
  for(const UV& a:plane[i])for(const UV& b:*rotated[j])if(!safe(a,b))return false;
  return true;
 }
 bool ratio_conflict(int i,int j){
  auto B1=rbounds[i%nb],B2=rbounds[j%nb],G1=gbounds[i/nb],G2=gbounds[(j%K)/nb],deltaA=abounds[j/K];
 auto sa=B1.s,ca=B1.c,sb=B2.s,cb=B2.c,ga=G1.c,gb=G2.c,ha=G1.s,hb=G2.s;
 auto x=sa*cb-ca*sb*deltaA.c;
 auto y=sb*ca-cb*sa*deltaA.c;
 auto num=deltaA.s*(sa*hb-sb*ha)+ga*x+gb*y;
 auto z1=sb*deltaA.s,z2=sa*deltaA.s;
 W denom=std::max(W(x.lowabs())*x.lowabs()+W(z1.lowabs())*z1.lowabs(),W(y.lowabs())*y.lowabs()+W(z2.lowabs())*z2.lowabs());
 if(W(num.highabs())*num.highabs()*40000<W(153)*153*denom)return true;
 if(sa.highabs()<Q/2 && sb.highabs()<Q/2){
   bool any=false;
   auto attempt=[&](Interval aS,Interval bS){
      auto xx=aS*cb-ca*bS*deltaA.c, yy=bS*ca-cb*aS*deltaA.c;
      auto zz1=bS*deltaA.s,zz2=aS*deltaA.s;
      auto nn=deltaA.s*(aS*hb-bS*ha)+ga*xx+gb*yy;
      W den=std::max(W(xx.lowabs())*xx.lowabs()+W(zz1.lowabs())*zz1.lowabs(),W(yy.lowabs())*yy.lowabs()+W(zz2.lowabs())*zz2.lowabs());
      return W(nn.highabs())*nn.highabs()*40000>=W(153)*153*den;
   };
   for(int ord=0;ord<2 && !any;ord++){
      auto hi=ord?sb:sa,lo=ord?sa:sb;
      if(lo.lowabs()>hi.highabs())continue;
      for(int t=0;t<16;t++){
        Interval r{(2*t+1)*Q/32,Q/32},one{Q,0};
        auto scaled=hi*r;
        if(scaled.lowabs()>lo.highabs()||scaled.highabs()<lo.lowabs())continue;
        if(attempt(ord?r:one,ord?one:r)){any=true;break;}
      }
   }
   if(!any)return true;
 }
 return false;
 }
 bool edge(int p,int r){
  int az=r/K-p/K;if(az<0)az+=na;
  int i=p%K,j=az*K+r%K;
  size_t key=(size_t(az)*ng+i/nb)*ng+((r%K)/nb);
  int word=(i%nb)*nb+(r%nb),blocksz=(nb*nb+63)/64;
  auto& v=blocks[key];if(v.empty())v.resize(2*blocksz);
  uint64_t mask=uint64_t(1)<<(word%64);word/=64;
  if(v[word]&mask)return bool(v[word+blocksz]&mask);v[word]|=mask;
  const auto&a=relative[i];const auto&b=relative[j];
  if(conflict(a,b)||plucker(i,j)||decisive(i,j,0,0))return false;
  Vec delta=a.p-b.p;double z=dot(a.u,b.u),s=dot(delta,a.u),t=dot(delta,b.u);
  if(decisive(i,j,-s,0)||decisive(i,j,0,t))return false;
  for(double reg:{0.,.01,.1,.45,1.}){double h=1+reg,det=h*h-z*z;
   if(det>1e-12&&decisive(i,j,(z*t-h*s)/det,(h*t-z*s)/det))return false;}
  if(ratio_conflict(i,j))return false;
  v[word+blocksz]|=mask;return true;
 }
 bool bundle(int ii,int jj,int kk,int ll,int required=-1)const{
  const Line &a=global[ii],&b=global[jj],&c=global[kk],&e=global[ll];
  const Line zero={{0,0,0},c.u,0,c.eu};
  for(int i=0;i<3;++i){if(required>=0&&i!=required)continue;
   if((i==1&&ii==jj)||(i==2&&kk==ll))continue;
   bool eliminated=false;
   int j=(i+1)%3,k=(i+2)%3;
   for(I x:{0,1,-1}){for(I y:{0,1,-1}){
    I v[3];v[i]=1;v[j]=x;v[k]=y;
    I co[]={v[0]+v[1],v[0]-v[1],-v[0]+v[2],-v[0]-v[2]};
    if(ii==jj){co[0]+=co[1];co[1]=0;}
    if(kk==ll){co[2]+=co[3];co[3]=0;}
    Vec pt=a.p*co[0]+b.p*co[1]+c.p*co[2]+e.p*co[3];
    pt={pt.x/2,pt.y/2,pt.z/2};
    I err=2+(abs(co[0])*a.ep+abs(co[1])*b.ep+abs(co[2])*c.ep+abs(co[3])*e.ep+1)/2;
    if(conflict({pt,a.u,err,a.eu},zero)){eliminated=true;break;}
   }if(eliminated)break;}
   if(!eliminated)return true;
  }
  return false;
 }
 const vector<pair<int,int>>& common(int delta,int b,int c){
  if(delta>na/2)delta-=na;if(delta< -na/2)delta+=na;
  thread_local static unordered_map<int,vector<pair<int,int>>> normals;int key=((delta+na/2)*nb+b)*nb+c;auto it=normals.find(key);if(it!=normals.end())return it->second;auto &out=normals[key];
  auto dot0=[](Vec v,Vec w){return v.x*w.x+v.y*w.y+v.z*w.z;};
  auto& first=n0[b*R];int off=((delta+na/2)*nb+c)*R;auto& second=nn[off];
  vector<int> js;for(int j=0;j<R;++j){auto &w=nn[off+j];if(abs(dot0(w.p,first.u))<=(w.ep+first.eu+8)*Q)js.push_back(j);}
  for(int i=0;i<R/2;++i){auto &v=n0[b*R+i];if(abs(dot0(v.p,second.u))>(v.ep+second.eu+8)*Q)continue;
   for(int j:js){auto &w=nn[off+j];auto diff=v.p-w.p;I rr=v.ep+w.ep;if(dot0(diff,diff)<=rr*rr)out.emplace_back(i,j);}}
  return out;
 }
 bool normals_fit(int p,int q,int r,int s,int type){
  int a=p/K,b=r/K,g1=(p/nb)%ng,g2=(q/nb)%ng,g3=(r/nb)%ng,g4=(s/nb)%ng;
  if(q/K!=a)g2=2*ng-1-g2;if(s/K!=b)g4=2*ng-1-g4;
  auto mid=[](Position x,Position y,Position a,Position b){I l=x.l+153*Q,h=y.h-153*Q;return l<=h&&a.l<=h&&a.h>=l&&b.l<=h&&b.h>=l;};
  for(auto [i,j]:common(b-a,p%nb,r%nb)){
   Position A=heights[g1*R+i],B=heights[g2*R+i],C=heights[g3*R+j],D0=heights[g4*R+j];
   if((type<=0&&(max(A.l,B.l)+153*Q<=min(C.h,D0.h)||max(C.l,D0.l)+153*Q<=min(A.h,B.h)))
     ||((type<0||type==1)&&(mid(A,B,C,D0)||mid(B,A,C,D0)))
     ||((type<0||type==2)&&(mid(C,D0,A,B)||mid(D0,C,A,B))))return true;
  }
  return false;
 }
 using Groups=unordered_map<uint64_t,vector<int>>;
 Groups previous;
 unordered_set<int> prior_vertices;
 bool using_parent=false;
 string dest,role_name;
 unsigned shard=0, shards=1;
 static uint64_t doubletkey(int a,int b){return (uint64_t(unsigned(a))<<32)|unsigned(b);}
 int parent(int raw)const{return (((raw/K)/2)*(ng/2)+((raw/nb)%ng)/2)*(nb/2)+(raw%nb)/2;}
 int check(int t1,int t2,int t3,const string &mode){
  vector<int> cand;
  if(t2<0||t2>2||mode!="third")throw runtime_error("invalid chart or mode");
  vector<uint64_t> supports(na*ng),left(na*ng),right(na*ng),both(na*ng),block(na*ng);
  const I dlo=76536*Q/100000,dhi=(76537*Q+99999)/100000;
  auto cosine=[&](I mid,I rad){
   while(mid>PiQ)mid-=2*PiQ;
   while(mid< -PiQ)mid+=2*PiQ;
   auto t=trig(mid);rad+=10;
   I e=2+ceilProduct(rad,min(Q,abs(t.s)+2+rad));return Bound{t.c-e,t.c+e};
  };
  for(int a=0;a<na;++a)for(int h=0;h<H;++h){
   const I az=angle(2*(H*a+h)+1,H*na),ar=3+PiQ/(H*na);
   auto c0=cosine(-az,ar),c1=cosine(angle(1,4)-az,ar),c2=cosine(angle(1,2)-az,ar);
   auto cb=cosine(angle(-1,4)-az,ar);
   for(int i=0;i<F;++i){
    auto cw=cosine(angle(12*F+2*t2*F+2*i+1,24*F)-az,ar+3+PiQ/(24*F));
    uint64_t bit=uint64_t(1)<<i;
    for(int g=0;g<ng;++g){
     auto y=yr[g];I lo=max(y.l/200,max(max(c0.l,c1.l),max(c2.l,cw.l))+dlo),hi=y.h/200;
     if(lo>hi)continue;
     int k=a*ng+g;supports[k]|=bit;
     bool l=(a>=na/2)&&lo<=min(hi,c0.h+dhi),r=lo<=min(hi,cw.h+dhi);
     if(l)left[k]|=bit;if(r)right[k]|=bit;if(l&&r)both[k]|=bit;
     if(max(lo,cb.l-dhi)<=min(hi,cb.h+dhi))block[k]|=bit;
    }
   }
  }
  for(int ag=0;ag<na*ng;++ag)if(supports[ag])for(int b=0;b<nb;++b){
   int a=ag/ng,g=ag%ng,par=((a/2)*(ng/2)+g/2)*(nb/2)+b/2;
   if(!using_parent||prior_vertices.count(par))cand.push_back(ag*nb+b);
  }
  int n=cand.size(),nw=(n+63)/64;
  vector<uint64_t> L(size_t(n)*nw);
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if((supports[cand[i]/nb]&supports[cand[j]/nb])&&edge(cand[i],cand[j])){
   L[i*nw+j/64]|=uint64_t(1)<<(j%64);L[j*nw+i/64]|=uint64_t(1)<<(i%64);
  }
  auto row=[&](int i){return L.data()+i*nw;};
  auto link=[&](int i,int j){return bool((row(i)[j/64]>>(j%64))&1);};
  struct Pair{int i,j;uint64_t m;};vector<Pair> first,second;
  vector<int> idx(size_t(na)*K,-1);for(int i=0;i<n;++i)idx[cand[i]]=i;
  vector<uint64_t> ls(n),rs(n);
  for(int i=0;i<n;++i){int raw=cand[i],ag=raw/nb,a=raw/K,g=ag%ng,b=raw%nb;
   ls[i]=left[ag];rs[i]=right[ag];if(mode!="stat")continue;
   I az=angle(2*a+1,na),ar=4+PiQ/na;auto phase=gbounds[g].s,tilt=rbounds[b].c;
   auto stationary=[&](I mid,I radius){
    while(mid>PiQ)mid-=2*PiQ;while(mid< -PiQ)mid+=2*PiQ;
    auto f=tilt*range({mid,radius+10}).s-phase;return f.lowabs()==0;
   };
   if(!stationary(-az,ar))ls[i]=0;
   uint64_t mask=rs[i];while(mask){int w=__builtin_ctzll(mask);mask&=mask-1;
    if(!stationary(angle(12*F+2*t2*F+2*w+1,24*F)-az,ar+3+PiQ/(24*F)))rs[i]&=~(uint64_t(1)<<w);}
  }
  for(int i=0;i<n;++i){int p=cand[i];auto si=ls[i];if(!si||p%nb>=nb/2)continue;
   for(int j=0;j<n;++j){int q=cand[j];auto mask=si&(mode=="stat"?rs[j]:ls[j]);
    if(!mask||!link(i,j))continue;
    if(abs(2*((p/nb)%ng)+1-ng)>abs(2*((q/nb)%ng)+1-ng))continue;
    if(using_parent&&!previous.count(doubletkey(parent(p),parent(q))))continue;
    if(unsigned(p)%shards!=shard)continue;first.push_back({i,j,mask});
   }
  }
  cout<<"grid "<<na<<" bin "<<t2<<" groups "<<first.size()<<" single "<<n<<endl;
  ofstream out(dest);out<<"N "<<na<<" "<<t2<<" "<<shard<<" "<<shards<<" "<<mode<<"\n";
  struct Choice{int ri,ei;uint64_t width;};
  unordered_map<uint64_t,vector<Choice>> table;
  for(auto x:first){auto p=cand[x.i],q=cand[x.j];table[doubletkey(parent(p),parent(q))].push_back({x.i,x.j,x.m});}
  vector<uint64_t> keys;for(auto &v:table)keys.push_back(v.first);sort(keys.begin(),keys.end());
  auto childnum=[&](int raw){return ((raw/K%2)*2+(raw/nb%ng)%2)*2+(raw%nb)%2;};
  auto kids=[&](int raw){array<int,8> ret;int A=raw/(K/4),G=(raw/(nb/2))%(ng/2),B=raw%(nb/2),k=0;
   for(int da=0;da<2;++da)for(int dg=0;dg<2;++dg)for(int db=0;db<2;++db)
    ret[k++]=idx[((2*A+da)*ng+2*G+dg)*nb+2*B+db];return ret;};
  vector<int> maxw(n);for(int h=0;h<n;++h)maxw[h]=63-__builtin_clzll(supports[cand[h]/nb]);
  uint64_t explored=0,response=0,poses=0;
  const int bs=64;cout<<"parent groups "<<keys.size()<<endl;
  for(size_t batch=0;batch<keys.size();batch+=bs){
   int nt=min(size_t(bs),keys.size()-batch);vector<string> records(nt);
   #pragma omp parallel for schedule(dynamic,1) reduction(+:explored,response,poses)
   for(int ii=0;ii<nt;++ii){auto key=keys[batch+ii];auto &group=table.at(key);
    array<int,8> R,E;R.fill(-1);E.fill(-1);array<uint64_t,64> width{};
    uint64_t pairmask=0;for(auto x:group){int i=childnum(cand[x.ri]),j=childnum(cand[x.ei]);R[i]=x.ri;E[j]=x.ei;
     uint64_t f=uint64_t(1)<<(8*i+j);auto mask=x.width;while(mask){int w=__builtin_ctzll(mask);mask&=mask-1;width[w]|=f;}pairmask|=f;}
    
    vector<pair<int,uint64_t>> pool;
    auto accept=[&](int h){
     if(h<0)return;unsigned col=0;
     for(int j=0;j<8;++j)if(E[j]>=0&&link(E[j],h))col|=1u<<j;
     if(!col)return;uint64_t mask=0;
     for(int i=0;i<8;++i)if(R[i]>=0&&link(R[i],h))mask|=uint64_t(col)<<(8*i);
     mask&=pairmask;if(mask)pool.emplace_back(h,mask);
    };
    if(using_parent){for(int raw:previous.at(key))for(int h:kids(raw))accept(h);}
    else for(int h=0;h<n;++h)accept(h);
    int m=pool.size();if(m<4)continue;sort(pool.begin(),pool.end());int mw=(m+63)/64;
    vector<uint64_t> sel(nw),adj(size_t(m)*mw);vector<int> words;
    for(auto [h,v]:pool){if(!sel[h/64])words.push_back(h/64);sel[h/64]|=uint64_t(1)<<(h%64);}
    for(int i=0;i<m;++i){auto dst=adj.data()+size_t(i)*mw;auto src=row(pool[i].first);int offset=0;
     for(int w:words){auto v=_pext_u64(src[w],sel[w]);int j=offset/64,bit=offset%64;
      if(j>=i/64)dst[j]|=v<<bit;if(bit&&j+1<mw&&j+1>=i/64)dst[j+1]|=v>>(64-bit);offset+=__builtin_popcountll(sel[w]);}
     dst[i/64]&=~uint64_t(0)<<(i%64);dst[i/64]&=~(uint64_t(1)<<(i%64));}
    ++explored;vector<uint64_t> ok(m),nbr(mw),ab(mw),notfull(mw,~uint64_t(0));vector<int> active(mw),nzs(mw);
    auto note=[&](int v,uint64_t hits){ok[v]|=hits;if(ok[v]==pool[v].second)notfull[v/64]&=~(uint64_t(1)<<(v%64));};
    for(int t=0;t<m;++t){
     int idt=pool[t].first;uint64_t rm=rs[idt];if(!rm)continue;
     auto bit=rm&-rm,tm=pool[t].second&width[__builtin_ctzll(bit)];if(!tm)continue;
     fill(nbr.begin(),nbr.end(),0);int nz=0;
     for(int i=0;i<m;++i){int id=pool[i].first;if((supports[cand[id]/nb]&bit)&&(pool[i].second&tm)&&link(idt,id)){
      if(!nbr[i/64])active[nz++]=i/64;nbr[i/64]|=uint64_t(1)<<(i%64);}}
     for(int z=0;z<nz;++z){int w=active[z];auto as=nbr[w];while(as){int a=64*w+__builtin_ctzll(as);as&=as-1;
      auto ri=adj.data()+size_t(a)*mw;auto am=tm&pool[a].second;int nz1=0;
      for(int j=z;j<nz;++j){int ww=active[j];ab[ww]=ri[ww]&nbr[ww];if(ab[ww])nzs[nz1++]=ww;}
      for(int j=0;j<nz1;++j){int z1=nzs[j];auto bs=ab[z1];while(bs){int b=z1*64+__builtin_ctzll(bs);bs&=bs-1;
       auto bm=am&pool[b].second;if(!bm)continue;auto rb=adj.data()+size_t(b)*mw;uint64_t hits=0;
       bool omit=!(bm&~(ok[a]&ok[b]&ok[t]));
       for(int v=j;v<nz1;++v){int y=nzs[v];auto cs=ab[y]&rb[y];if(omit)cs&=notfull[y];
        while(cs){int c=64*y+__builtin_ctzll(cs);cs&=cs-1;auto cm=bm&pool[c].second;hits|=cm;note(c,cm);}}
       note(b,hits);note(a,hits);note(t,hits);
      }}
     }}
    }
    array<vector<int>,64> outv;for(int h=0;h<m;++h){auto v=ok[h];while(v){int t=__builtin_ctzll(v);v&=v-1;outv[t].push_back(cand[pool[h].first]);}}
    ostringstream rec;for(int t=0;t<64;++t)if(!outv[t].empty()){++response;poses+=outv[t].size();
     rec<<"E "<<cand[R[t/8]]<<" "<<cand[E[t%8]]<<" "<<outv[t].size();for(int h:outv[t])rec<<" "<<h;rec<<"\n";}
    records[ii]=rec.str();
   }
   for(auto &rec:records)out<<rec;out.flush();
   if(batch%(bs*8)==0)cerr<<"done "<<batch+nt<<"/"<<keys.size()<<" pairs "<<response<<" marks "<<poses<<endl;
  }
  out<<"end "<<response<<" "<<poses<<"\n";out.close();if(!out)throw runtime_error("write failure");
  cout<<"tested "<<explored<<" remainingGroups "<<response<<" singletonAssignments "<<poses<<endl;
  return response>0;
 }
};
int main(int argc,char**argv){if(argc<5)throw runtime_error("N BIN OUT [PARENT] [SHARD COUNT]");int n=stoi(argv[1]),bi=stoi(argv[2]);Grid g(n,32);g.dest=argv[3];g.role_name=argv[4];if(g.role_name!="stat"&&g.role_name!="third")throw runtime_error("invalid role");
 if(argc>=6&&string(argv[5])!="-"){
  g.using_parent=true;
  ifstream in(argv[5]);string line;int nn,bb,sh,ns;
  getline(in,line);{istringstream is(line);string t,rr;if(!(is>>t>>nn>>bb>>sh>>ns>>rr)||rr!=g.role_name||t!="N"||nn*2!=n||bb!=bi||sh!=0||ns!=1)throw runtime_error("invalid parent header");}
  uint64_t lines=0,poses=0,want=~uint64_t(0),wantp=0;
  while(getline(in,line)){istringstream is(line);string t;is>>t;
   if(t=="end"){is>>want>>wantp;continue;}
   int p,q,k;if(t!="E"||!(is>>p>>q>>k)||k<4)throw runtime_error("malformed group");
   auto &v=g.previous[g.doubletkey(p,q)];if(!v.empty())throw runtime_error("duplicate parent group");
   g.prior_vertices.insert(p);g.prior_vertices.insert(q);
   for(int i=0;i<k;++i){int h;if(!(is>>h))throw runtime_error("invalid pose");v.push_back(h);g.prior_vertices.insert(h);}
   ++lines;poses+=k;
  }if(lines!=want||poses!=wantp)throw runtime_error("incomplete core");
 }
 if(argc>=8){g.shard=stoul(argv[6]);g.shards=stoul(argv[7]);}
 auto r=g.check(4,bi,0,g.role_name);cout<<"result,"<<bi<<","<<r<<endl;
}
