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
struct Grid{
 int na,ng,nb,K,qa;
 static constexpr int F=4,H=8;
 struct Bound{I l,h;};
 vector<Bound> proj,yr;
 vector<Line> global,relative,vertex;
 vector<array<int,8>> indices;
 vector<uint64_t> evaluated;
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
 vector<uint64_t> comp,anchor;
 Grid(int n,int q):na(n),ng(n/2),nb(n/4),K(ng*nb),qa(q){
  vector<Line> lines;
  for(int a=0;a<na;++a)for(int g=0;g<ng;++g)for(int b=0;b<nb;++b){
   int aa=(a>na/2?a-na:a);
   lines.push_back(build(arc(2*aa,na,na),arc(2*g+1-ng,2*ng,2*ng),arc(2*b+1,2*nb,2*nb)));
  }
  comp.resize(size_t(na)*K*K/64);
  if(K%64)throw runtime_error("unaligned cache");
  for(int i=0;i<K;++i)if(!certify(lines[i],lines[i],0,0))throw runtime_error("nonconflicting cell");
  evaluated.resize(comp.size());relative=move(lines);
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
  for(int g=0;g<ng;++g){
   Cell G=arc(2*g+1-ng,2*ng,2*ng);
   yr.push_back({200*(trig(abs(G.m)+G.r).c-2),200*(trig(max(I{0},abs(G.m)-G.r)).c+2)});
  }
  proj.resize(na*H*qa*F);
  for(int a=0;a<na*H;++a)for(int t=0;t<qa;++t)for(int f=0;f<F;++f){
   int den=qa*F*na*H;
   int num=(t?(2*t*F+2*f+1-F):0)*na*H-(2*a+1)*qa*F;
   if(num>den)num-=2*den;if(num< -den)num+=2*den;
   Cell T={angle(num,den),5+PiQ/(na*H)+(t?PiQ/(qa*F)+1:0)};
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
 bool edge(int p,int r){
  int az=r/K-p/K;if(az<0)az+=na;
  int i=p%K,j=az*K+r%K;size_t idx=(size_t(az)*K+i)*K+r%K;
  uint64_t mask=uint64_t(1)<<(idx%64);
  if(evaluated[idx/64]&mask)return bool(comp[idx/64]&mask);
  evaluated[idx/64]|=mask;
  const auto&a=relative[i];const auto&b=relative[j];
  if(conflict(a,b)||plucker(i,j)||decisive(i,j,0,0))return false;
  Vec delta=a.p-b.p;double z=dot(a.u,b.u),s=dot(delta,a.u),t=dot(delta,b.u);
  if(decisive(i,j,-s,0)||decisive(i,j,0,t))return false;
  for(double reg:{0.,.01,.1,.45,1.}){double h=1+reg,det=h*h-z*z;
   if(det>1e-12&&decisive(i,j,(z*t-h*s)/det,(h*t-z*s)/det))return false;}
  comp[idx/64]|=mask;return true;
 }
 int check(int t1,int t2,int t3,const string &mode){
  uint64_t tup=1ull|(1ull<<t1)|(1ull<<t2)|(1ull<<t3);vector<int> cand;
  int ts[]={0,t1,t2,t3,qa};
  vector<uint64_t> supports(na*ng);
  for(int i=0;i<F*F*F;++i){
   uint64_t bit=uint64_t(1)<<i;
   int fs[]={0,i/(F*F),(i/F)%F,i%F,0};
   int left[5],right[5];
   for(int t=0;t<5;++t){
    left[t]=2*F*ts[t]+(t==0||t==4?0:2*fs[t]-F);
    right[t]=left[t]+((t==0||t==4)?0:2);
   }
   bool solv=true;
   for(int t=1;t<5;++t){left[t]=max(left[t],left[t-1]+qa*F/4);if(left[t]>right[t])solv=false;}
   if(!solv)continue;
   for(int ag=0;ag<na*ng;++ag)if((anchor[ag]&tup)==tup){
    int a=ag/ng,g=ag%ng;auto yy=yr[g];
    for(int h=0;h<H;++h){
     array<Bound,4> b;I ys[10]={yy.l,yy.h};
     for(int t=0;t<4;++t){
      b[t]=proj[((a*H+h)*qa+ts[t])*F+fs[t]];
      ys[2+2*t]=b[t].l+153*Q;ys[3+2*t]=b[t].h-153*Q;
     }
     for(auto y:ys)if(y>=yy.l&&y<=yy.h){
      int pos=0,neg=0;
      for(int t=0;t<4;++t){if(y<=b[t].h-153*Q)pos|=1<<t;if(y>=b[t].l+153*Q)neg|=1<<t;}
      if((pos|neg)!=15)continue;
      supports[ag]|=bit;
     }
     if(supports[ag]&bit)break;
    }
   }
  }
  for(int ag=0;ag<na*ng;++ag)if(supports[ag])for(int b=0;b<nb;++b){
   int a=ag/ng,g=ag%ng,par=((a/2)*(ng/2)+g/2)*(nb/2)+b/2;
   if(!restrict_core||coarse.count(par))cand.push_back(ag*nb+b);
  }
  int n=cand.size(),nw=(n+63)/64;
  vector<uint64_t> L(size_t(n)*nw);
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if((supports[cand[i]/nb]&supports[cand[j]/nb])&&edge(cand[i],cand[j])){
   L[i*nw+j/64]|=uint64_t(1)<<(j%64);if(mode!="core")L[j*nw+i/64]|=uint64_t(1)<<(i%64);
  }
  auto row=[&](int i){return L.data()+i*nw;};
  if(mode=="core"){
   long long cliques=0;vector<bool> core(n);
  for(int i=0;i<n;++i)for(int j=i+1;j<n;++j)if((row(i)[j/64]>>(j%64))&1){
   for(int z=j/64;z<nw;++z){uint64_t co=row(i)[z]&row(j)[z];while(co){int k=z*64+__builtin_ctzll(co);co&=co-1;
    for(int w=k/64;w<nw;++w){uint64_t co2=row(i)[w]&row(j)[w]&row(k)[w];while(co2){int l=w*64+__builtin_ctzll(co2);co2&=co2-1;
     uint64_t mask=supports[cand[i]/nb]&supports[cand[j]/nb]&supports[cand[k]/nb]&supports[cand[l]/nb];
     if(mask)for(int v=l/64;v<nw;++v){uint64_t last=row(i)[v]&row(j)[v]&row(k)[v]&row(l)[v];
      while(last){int h=v*64+__builtin_ctzll(last);last&=last-1;if(mask&supports[cand[h]/nb]){++cliques;core[i]=core[j]=core[k]=core[l]=core[h]=true;}}
     }
    }}
   }}
  }
  cout<<"N "<<na<<" anchors "<<t1<<" "<<t2<<" "<<t3<<" candidate_vertices "<<n<<" cliques "<<cliques<<" core_vertices "<<count(core.begin(),core.end(),true)<<endl;
  for(int i=0;i<n;++i)if(core[i])cout<<"v "<<cand[i]<<'\n';
   return cliques>0;
  }
  using Bits=vector<uint64_t>;
  function<bool(Bits,int,uint64_t)> search=[&](Bits candidates,int need,uint64_t allowed){
   Bits uncolored=candidates;vector<int> order,color;int c=0;
   if(need==1){for(int w=0;w<nw;++w)if(candidates[w])return true;return false;}
   int start=0;
   while(start<nw){
    while(start<nw&&!uncolored[start])++start;if(start==nw)break;
    ++c;Bits independent=uncolored;
    for(int w=start;w<nw;++w)while(independent[w]){
     int z=__builtin_ctzll(independent[w]),v=w*64+z;
     uint64_t m=uint64_t(1)<<z;uncolored[w]&=~m;independent[w]&=~m;
     order.push_back(v);color.push_back(c);
     for(int j=w;j<nw;++j)independent[j]&=~row(v)[j];
    }
   }
   for(int ii=int(order.size())-1;ii>=0;--ii){
    if(color[ii]<need)return false;
    int v=order[ii];uint64_t m=allowed&supports[cand[v]/nb];
    Bits next(nw);for(int w=0;w<nw;++w){
     uint64_t avail=candidates[w]&row(v)[w];
     while(avail){int z=__builtin_ctzll(avail);avail&=avail-1;
      if(m&supports[cand[64*w+z]/nb])next[w]|=uint64_t(1)<<z;}
    }
    if(search(move(next),need-1,m))return true;
    candidates[v/64]&=~(uint64_t(1)<<(v%64));
   }
   return false;
  };
  Bits initial(nw,~uint64_t(0));if(n%64)initial.back()=(uint64_t(1)<<(n%64))-1;
  return search(move(initial),5,~uint64_t(0));
 }
};
int main(int argc,char**argv){
 int n=argc>1?stoi(argv[1]):64,q=32;
 set<array<int,3>> pending;
 bool has_prior=argc==4;
 if(has_prior){ifstream f(argv[3]);string line;while(getline(f,line)){
  int a,b,c,status;if(sscanf(line.c_str(),"%d,%d,%d,%d",&a,&b,&c,&status)==4&&status)pending.insert({a,b,c});}
  if(!f.eof())throw runtime_error("missing prior file");
 }
 Grid G(n,q);
 if(argc==7){
  G.restrict_core=true;ifstream f(argv[6]);string line;int cq=-1,ct1=-1,ct2=-1,ct3=-1,num=-1;long long count=-1;
  while(getline(f,line)){
   int id;if(sscanf(line.c_str(),"v %d",&id)==1)G.coarse.insert(id);
   int total;
   if(sscanf(line.c_str(),"N %d anchors %d %d %d candidate_vertices %d cliques %lld core_vertices %d",&cq,&ct1,&ct2,&ct3,&total,&count,&num)==7){}
  }
  if(!f.eof()||cq*2!=n||ct1!=stoi(argv[3])||ct2!=stoi(argv[4])||ct3!=stoi(argv[5])||int(G.coarse.size())!=num)throw runtime_error("inconsistent parent core");
 }
 int total=0,bad=0;
 cout<<"a,b,c,candidate_five_clique\n";
 for(int a=1;a<q;++a)for(int b=a+1;b<q;++b)for(int c=b+1;c<q;++c){
  array<int,5> t={0,a,b,c,q};
  bool ok=true;
  for(int i=0;i<4;++i)for(int j=i+1;j<=4;++j)
   if(2*(t[j]-t[i])+(i!=0)+(j!=4)<(j-i)*q/4)ok=false;
  int g[]={a,b-a,c-b,q-c};
  for(int j=0;j<3;++j)if(2*g[j]-(j?2:1)>2*g[3]+1)ok=false;
  if(2*g[0]-1>2*g[2]+2)ok=false;
  if((has_prior&&!pending.count({a,b,c}))||!ok||(argc>5&&(stoi(argv[3])!=a||stoi(argv[4])!=b||stoi(argv[5])!=c)))continue;
  int res=G.check(a,b,c,argc>2?string(argv[2]):"general");
  cout<<a<<","<<b<<","<<c<<","<<res<<endl;++total;bad+=res;
 }
 cerr<<"grid "<<n<<" anchor cells "<<total<<" excluded "<<total-bad<<" unresolved "<<bad<<"\n";
}
