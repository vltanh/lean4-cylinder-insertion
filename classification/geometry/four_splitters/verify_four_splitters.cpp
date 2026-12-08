#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <fstream>
#include <set>
#include <string>
#include <limits>
#include <map>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>
using I=std::int64_t;
using W=__int128_t;
constexpr I Q=I{1}<<26,D=I{1}<<16; // Angles are dyadic multiples of pi.
struct Trig{I c,s;};
struct Cell{I m,r;};
struct Vec{
 I x,y,z;
 Vec operator-(Vec b)const{return{x-b.x,y-b.y,z-b.z};}
 Vec operator+(Vec b)const{return{x+b.x,y+b.y,z+b.z};}
 Vec operator*(I t)const{return{x*t,y*t,z*t};}
};
struct Line{Vec p,u;I ep,eu;};
I mul(I x,I y){return x*y/Q;}
I ceilProduct(I x,I y){return (x*y+Q-1)/Q;}
Trig trig(I i){
 i%=2*Q;if(i>Q)i-=2*Q;if(i < -Q)i+=2*Q;
 static std::map<I,Trig> table;auto it=table.find(i);
 if(it!=table.end())return it->second;
 if(std::abs(i)>4*Q)throw std::runtime_error("Taylor domain");
 mpq_class x=mpq_class(i,Q)*mpq_class("3141592653589793/1000000000000000");
 mpq_class t(1),c(1),s(0);
 for(int k=1;k<=32;++k){
  t=t*x/k;
  switch(k%4){case 0:c+=t;break;case 1:s+=t;break;case 2:c-=t;break;case 3:s-=t;break;}
 }
 auto round=[](mpq_class q){q*=Q;mpz_class z=q.get_num()/q.get_den();return z.get_si();};
 return table[i]={round(c),round(s)};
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


using Box=std::array<Cell,3>;
I rad(I units){return (22*units+6)/7;}
I wideceil(W v){return I((v+Q-1)/Q);}
I sqrt_ceil(W v){
 if(v<=0)return 0;
 I ret=std::sqrt(double(v));while(W(ret)*ret<v)ret++;while(ret && W(ret-1)*(ret-1)>=v)ret--;return ret;
}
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
 auto v=trig(t.m);I r=rad(t.r);
 I ec=2+wideceil(W(std::abs(v.s)+2)*r+(W(r)*r+1)/2);
 I es=2+wideceil(W(std::abs(v.c)+2)*r+(W(r)*r+1)/2);
 return {{v.c,std::min(2*Q+2,ec)},{v.s,std::min(2*Q+2,es)}};
}
I triple_radius(I angle,Trig p,Trig q){ // norm of the horizontal projection of a point with vertical coordinate p.s*q.s
 I lower=std::max(I(0),std::abs(mul(p.s,q.s))-6);
 I h=sqrt_ceil(W(Q)*Q-W(lower)*lower);
 return ceilProduct(rad(angle),h);
}
Line pose(Cell a,Cell g,Cell b){
 auto A=trig(a.m),G=trig(g.m),B=trig(b.m);
 I bg=mul(B.c,G.s);
 return {{-mul(A.c,G.c)+mul(A.s,bg),-mul(A.s,G.c)-mul(A.c,bg),-mul(B.s,G.s)},
         {mul(A.s,B.s),-mul(A.c,B.s),B.c},
         triple_radius(a.r,B,G)+rad(g.r)+ceilProduct(rad(b.r),std::min(Q,std::abs(G.s)+2))+32,
         rad(b.r)+ceilProduct(rad(a.r),std::min(Q,std::abs(B.s)+2))+32};
}
#include <random>
#include <sstream>
using namespace std;
struct Pose{std::array<Cell,3> coord; SI bb,gg; Line mid;array<Line,8> verts;I cr,cp;uint64_t mask;};
Cell segment(Cell root,int i,int n){
 if(root.r%n)throw runtime_error("inexact equal subdivision");
 I rr=root.r/n;return {root.m-root.r+(2*i+1)*rr,rr};
}
Pose build_pose(const Box& bx,uint64_t mask){
 Cell a=bx[0],g=bx[1],b=bx[2];Pose p;p.coord={a,g,b}; p.bb=range(b);p.gg=range(g);p.mid=pose(a,g,b);p.mask=mask;
 if(!certify(p.mid,p.mid,0,0))throw runtime_error("box admits coincident feet");
 for(int i=0;i<8;++i){Cell z[]={a,g,b};for(int j=0;j<3;++j)z[j]={z[j].m+((i>>j)&1?1:-1)*z[j].r,0};p.verts[i]=pose(z[0],z[1],z[2]);}
 I ra=rad(a.r),rb=rad(b.r),rg=rad(g.r);p.cr=(ra*ra+rb*rb+2*Q-1)/(2*Q)+100;p.cp=(rg*rg+2*Q-1)/(2*Q);
 return p;
}
bool decisive(const Pose& a,const Pose& b,double s,double t){
 if(!(abs(s)<64&&abs(t)<64))return false;
 I S=llround(s*D),T=llround(t*D);
 I rhs=153*Q*D/200-a.cr*(D+abs(S))-b.cr*(D+abs(T))-(a.cp+b.cp)*D;if(rhs<=0)return false;
 W rr=W(rhs)*rhs;
 auto sq=[](Vec v){return W(v.x)*v.x+W(v.y)*v.y+W(v.z)*v.z;};
 Vec center=(a.mid.p-b.mid.p)*D+a.mid.u*S-b.mid.u*T;if(sq(center)>=rr)return false;
 array<Vec,8> pts;for(int k=0;k<8;++k)pts[k]=b.verts[k].p*D+b.verts[k].u*T;
 for(auto &v:a.verts){Vec pt=v.p*D+v.u*S;for(Vec q:pts)if(sq(pt-q)>=rr)return false;}
 return true;
}
bool possible(const Pose&a,const Pose&b){
 if(!(a.mask&b.mask)||conflict(a.mid,b.mid)||decisive(a,b,0,0))return false;
 auto deltaA=range({b.coord[0].m-a.coord[0].m,b.coord[0].r+a.coord[0].r});
 auto sa=a.bb.s,ca=a.bb.c,sb=b.bb.s,cb=b.bb.c,ga=a.gg.c,gb=b.gg.c,ha=a.gg.s,hb=b.gg.s;
 auto x=sa*cb-ca*sb*deltaA.c;
 auto y=sb*ca-cb*sa*deltaA.c;
 auto num=deltaA.s*(sa*hb-sb*ha)+ga*x+gb*y;
 auto z1=sb*deltaA.s,z2=sa*deltaA.s;
 W denom=std::max(W(x.lowabs())*x.lowabs()+W(z1.lowabs())*z1.lowabs(),W(y.lowabs())*y.lowabs()+W(z2.lowabs())*z2.lowabs());
 if(W(num.highabs())*num.highabs()*40000<W(153)*153*denom)return false;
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
   if(!any)return false;
 }
 Vec delta=a.mid.p-b.mid.p;double z=dot(a.mid.u,b.mid.u),s=dot(delta,a.mid.u),t=dot(delta,b.mid.u);
 if(decisive(a,b,-s,0)||decisive(a,b,0,t))return false;
 for(double reg:{0.,.02,.1,.4,1.}){double h=1+reg,det=h*h-z*z;if(det>1e-12&&decisive(a,b,(z*t-h*s)/det,(h*t-z*s)/det))return false;}
 return true;
}

bool allowed(Cell a,Cell g,Cell x){
 I q=153*Q/200;
 I amin=max(I(0),abs(a.m)-a.r);
 if(trig(max(I(0),g.m-g.r)).c+trig(Q/8+amin).c+4<q)return false;
 I diff=max(I(0),abs(a.m-x.m)-a.r-x.r);
 if(diff>Q)throw runtime_error("angle bound out of range");
 if(trig(g.m+g.r).c-2>trig(diff).c+2-q)return false;
 return true;
}

using Triple=array<Pose,3>;
Cell domain;
uint64_t maskpose(Cell a,Cell g){
    uint64_t mask=0;for(int k=0;k<64;k++)if(allowed(a,g,segment(domain,k,64)))mask|=uint64_t(1)<<k; return mask;
}
struct Memo{
    int depth=0;
    uint64_t nodes=0,fail=0;
} memo;
int maxdepth;
bool certify_triple(Triple &tri,int d){
    memo.depth=max(memo.depth,d);++memo.nodes;
    if(d>=maxdepth){memo.fail++;return false;}
    int who=0, coord=0; I widest=0;
    for(int i=0;i<3;i++)for(int j=0;j<3;j++){
        I w=tri[i].coord[j].r*(j==1?2:1); if(w>widest){widest=w;who=i;coord=j;}
    }
    auto origin=tri[who];
    for(int side=0;side<2;side++){
        auto c=origin.coord; c[coord]=segment(c[coord],side,2); Box bx=c;
        uint64_t mask=(coord==2 ? origin.mask : maskpose(c[0],c[1]));
        if(!(mask&tri[(who+1)%3].mask&tri[(who+2)%3].mask))continue;
        tri[who]=build_pose(bx,mask);
        if(possible(tri[who],tri[(who+1)%3]) && possible(tri[who],tri[(who+2)%3]) && !certify_triple(tri,d+1)){tri[who]=origin;return false;}
    }
    tri[who]=origin; return true;
}
int main(int argc,char**argv){
 if(argc!=2)return 2;
 int n=8,which=stoi(argv[1]),num=16;maxdepth=72; if(which<0 || which>=num)return 2;
 Box b={Cell{0,13*Q/64},Cell{63*Q/128,9*Q/128},Cell{Q/2,Q/2}};
 domain=segment({11*Q/64,11*Q/64},which,num);
 vector<Pose> all;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    Box v=b;v[0]=segment(b[0],i,n);v[1]=segment(b[1],j,n);
    uint64_t mask=maskpose(v[0],v[1]);
    if(!mask)continue;
    for(int k=0;k<n;k++){v[2]=segment(b[2],k,n);all.push_back(build_pose(v,mask));}
 }
 mt19937 rng(4421);shuffle(all.begin(),all.end(),rng);
 int m=all.size();vector<vector<uint64_t>> rows;uint64_t edge=0;
 for(int i=0;i<m;++i){vector<uint64_t> row((i+63)/64);
  for(int j=0;j<i;++j)if(possible(all[i],all[j])){
   uint64_t mask=all[i].mask&all[j].mask;
   for(size_t w=0;w<rows[j].size();++w){auto co=row[w]&rows[j][w];while(co){int k=w*64+__builtin_ctzll(co);co&=co-1;if(mask&all[k].mask){Triple tri={all[i],all[j],all[k]}; if(!certify_triple(tri,0)){cout<<"OPEN "<<which<<" "<<memo.nodes<<" "<<memo.depth<<std::endl;return 1;}}}}
   row[j/64]|=uint64_t(1)<<(j%64);edge++;
  }
  rows.push_back(move(row));
 }
 cout<<n<<","<<which<<","<<num<<","<<m<<","<<edge<<","<<memo.nodes<<","<<memo.depth<<",0\n";
}
