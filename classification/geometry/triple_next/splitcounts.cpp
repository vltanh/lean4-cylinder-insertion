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
 vector<Line> relative,vertex;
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

  if(K%64)throw runtime_error("unaligned cache");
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
 int check(int t1,int t2,int t3,const string &mode){
  uint64_t tup=1ull|(1ull<<t1)|(1ull<<t2);vector<int> cand;
  int ts[]={0,t1,t2,qa};
  vector<uint64_t> supports(na*ng),split(na*ng),sep(na*ng);
  for(int i=0;i<(t2==8?1:F);++i){
   if(t2==18&&i>=F/2)continue;
   if(t2==13&&180*(2*t2*F+2*i+2-F)<144*qa*F)continue;
   uint64_t bit=uint64_t(1)<<i;
   int fs[]={0,0,i,0};
   for(int ag=0;ag<na*ng;++ag)if((anchor[ag]&tup)==tup){
    int a=ag/ng,g=ag%ng;auto yy=yr[g];
    for(int h=0;h<H;++h){
     array<Bound,3> b;I ys[8]={yy.l,yy.h};
     for(int t=0;t<3;++t){
      b[t]=proj[((a*H+h)*qa+ts[t])*F+fs[t]];
      ys[2+2*t]=b[t].l+153*Q;ys[3+2*t]=b[t].h-153*Q;
     }
     for(auto y:ys)if(y>=yy.l&&y<=yy.h){
      int pos=0,neg=0;
      for(int t=0;t<3;++t){if(y<=b[t].h-153*Q)pos|=1<<t;if(y>=b[t].l+153*Q)neg|=1<<t;}
      if((pos|neg)!=7)continue;
      bool separated=(pos==7||neg==7),different=((pos&3)==3&&(neg&4))||((neg&3)==3&&(pos&4));
      if(t2==8&&!separated)continue;
      if(separated||different)supports[ag]|=bit;if(different)split[ag]|=bit;if(separated)sep[ag]|=bit;
     }

    }
   }
  }
  for(int ag=0;ag<na*ng;++ag)supports[ag]=sep[ag];
  for(int ag=0;ag<na*ng;++ag)if(supports[ag] && (mode.find("same")==string::npos || ag%ng>=ng/2))for(int b=0;b<nb;++b){
   int a=ag/ng,g=ag%ng,par=((a/2)*(ng/2)+g/2)*(nb/2)+b/2;
   if(!restrict_core||coarse.count(par))cand.push_back(ag*nb+b);
  }
  int n=cand.size(),nw=(n+63)/64;
  vector<uint64_t> L(size_t(n)*nw);
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if((supports[cand[i]/nb]&supports[cand[j]/nb])&&edge(cand[i],cand[j])){
   L[i*nw+j/64]|=uint64_t(1)<<(j%64);L[j*nw+i/64]|=uint64_t(1)<<(i%64);
  }
  auto row=[&](int i){return L.data()+i*nw;};
  using Bits=vector<uint64_t>;
  bool full=(mode=="core");Bits unused(nw,~uint64_t(0));vector<int> path;uint64_t witnesses=0;
  auto mark=[&](int v){unused[v/64]&=~(uint64_t(1)<<(v%64));};
  function<bool(Bits,int,uint64_t,uint64_t)> search=[&](Bits candidates,int need,uint64_t allowed,uint64_t split_used){
   Bits uncolored=candidates;vector<int> order,color;int c=0;
   if(full){
    bool missing=false;for(int v:path)if((unused[v/64]>>(v%64))&1){missing=true;break;}
    if(!missing)for(int w=0;w<nw;++w)if(candidates[w]&unused[w]){missing=true;break;}
    if(!missing)return false;
   }
   if(need==1){bool any=false;
    for(int w=0;w<nw;++w){uint64_t avail=candidates[w];while(avail){int v=w*64+__builtin_ctzll(avail);avail&=avail-1;
     if(allowed&supports[cand[v]/nb]&(split_used|split[cand[v]/nb])){if(!full)return true;mark(v);any=true;++witnesses;}}}
    if(any)for(int v:path)mark(v);return false;}
   vector<int> active;for(int w=0;w<nw;++w)if(candidates[w])active.push_back(w);
   if(need==2){
    bool any=false;
    for(size_t z=0;z<active.size();++z){int w=active[z];auto left=candidates[w];
     while(left){int q=__builtin_ctzll(left);left&=left-1;int v=64*w+q;
      uint64_t m=allowed&supports[cand[v]/nb],sv=split_used|split[cand[v]/nb];
      bool hit=false;
      for(size_t t=z;t<active.size();++t){int w2=active[t];auto right=row(v)[w2]&(w2==w?left:candidates[w2]);
       while(right){int r=64*w2+__builtin_ctzll(right);right&=right-1;
        if(!(m&supports[cand[r]/nb]&(sv|split[cand[r]/nb])))continue;
        if(!full)return true;mark(r);hit=true;++witnesses;}}
      if(hit){mark(v);any=true;}
     }
    }
    if(any)for(int v:path)mark(v);return false;
   }
   size_t start=0;
   while(start<active.size()){
    while(start<active.size()&&!uncolored[active[start]])++start;if(start==active.size())break;
    ++c;Bits independent=uncolored;
    for(size_t pos=start;pos<active.size();++pos){int w=active[pos];while(independent[w]){
     int z=__builtin_ctzll(independent[w]),v=w*64+z;
     uint64_t m=uint64_t(1)<<z;uncolored[w]&=~m;independent[w]&=~m;
     order.push_back(v);color.push_back(c);
     for(size_t j=pos;j<active.size();++j)independent[active[j]]&=~row(v)[active[j]];
    }}
   }
   for(int ii=int(order.size())-1;ii>=0;--ii){
    if(color[ii]<need)return false;
    int v=order[ii];uint64_t m=allowed&supports[cand[v]/nb];
    Bits next(nw);for(int w:active){
     uint64_t avail=candidates[w]&row(v)[w];
     while(avail){int z=__builtin_ctzll(avail);avail&=avail-1;
      if(m&supports[cand[64*w+z]/nb])next[w]|=uint64_t(1)<<z;}
    }
    path.push_back(v);if(search(move(next),need-1,m,split_used|split[cand[v]/nb]))return true;path.pop_back();
    candidates[v/64]&=~(uint64_t(1)<<(v%64));
   }
   return false;
  };
  Bits initial(nw,~uint64_t(0));if(n%64)initial.back()=(uint64_t(1)<<(n%64))-1;
  bool yes=search(move(initial),mode.back()-48,~uint64_t(0),~uint64_t(0));
  if(full){int count=0;for(int v=0;v<n;++v)if((unused[v/64]>>(v%64)&1)==0)++count;
   cout<<"N "<<na<<" angle "<<t2<<" witnesses "<<witnesses<<" core "<<count<<endl;
   for(int v=0;v<n;++v)if((unused[v/64]>>(v%64)&1)==0)cout<<"v "<<cand[v]<<'\n';return witnesses>0;}
  return yes;
 }
};
int main(int argc,char**argv){
 int n=stoi(argv[1]),b=stoi(argv[2]);string mode=argv[3];Grid G(n,32);
 if(argc>4){ifstream in(argv[4]);string line;int nn=-1,bb=-1,cc=-1;unsigned long long ww;
  while(getline(in,line)){int id;if(sscanf(line.c_str(),"v %d",&id)==1)G.coarse.insert(id);
   if(sscanf(line.c_str(),"N %d angle %d witnesses %llu core %d",&nn,&bb,&ww,&cc)==4){}}
  if(!in.eof()||nn*2!=n||bb!=b||cc!=int(G.coarse.size()))throw runtime_error("invalid parent core");G.restrict_core=true;
 }
 int result=G.check(4,b,0,mode);cout<<"result,"<<b<<","<<result<<endl;
}
