#define CYLINDER_WINGS_NO_MAIN
#include "trivalent_wings.cpp"
#undef CYLINDER_WINGS_NO_MAIN
// The endpoint is the unknown common turning line, reconstructed independently
// from either of the trivalent outer hubs.
struct Chain {Cell cell; I angle; int quadrant; Axis end; };
Axis trace(I R,I x,int quad){
 auto sinhalf=[](ll p){I y(p,p);return I(2)*y*iv(I(1)+sq(y));};
 auto coshalf=[](ll p){I y(p,p);return (I(1)-sq(y))*iv(I(1)+sq(y));};
 I s(sinhalf(x.l).l,sinhalf(x.h).h),c(coshalf(x.h).l,coshalf(x.l).h);
 if(quad&1)s=-s;if(quad&2)c=-c;
 I k2=R*(I(2)-R),k=rt(k2),b=rt(I(2)*R+sq(R)+k2*sq(c)),half(Q/2,Q/2);
 V p{I(1)-(sq(R)+k2*sq(c))*half,k*s*b*half,k*c};
 V d{k2*c*s,k*c*(b-k2*sq(s)*iv(b))*half,-k*s};
 I minimum=norm(d);
 if(minimum.l<=0) return {p,{{I(-Q,Q),I(-Q,Q),I(-Q,Q)}}};
 return {p,times(iv(rt(minimum)),d)};
}
V transform(Axis f,V v){
 V y=cross(f.u,f.p);
 return add(add(times(v[0],f.p),times(v[1],y)),times(v[2],f.u));
}
bool makechain(I R,Cell c,I angle,int quadrant,Chain& C){
 auto p=c.p;Axis root{{I(1),I(0),I(0)},{I(0),I(0),I(1)}},F=trace(R,angle,quadrant);
 F={transform(p.out,F.p),transform(p.out,F.u)};
 if(close(root,F,sq(R))||close(p.low,F,sq(R)))return false;
 V plane=cross(p.low.u,F.u);
 if(!overlap(dot(plane,torque(root,p.out)),I(0)))return false;
 for(auto T:stable_torques(root,p.out,R))if(overlap(dot(plane,T),I(0))){
  C={c,angle,quadrant,F};return true;
 }
 return false;
}
bool samevec(V a,V b){
 for(int i=0;i<3;i++)if(!overlap(a[i],b[i]))return false;return true;
}
bool different(Chain a,Chain b,int h,I rr){
 auto p=a.cell.p,q=flip(b.cell.p,h);Axis F=a.end,G=b.end;flip(G,h);
 if(!samevec(F.p,G.p)||(!samevec(F.u,G.u)&&!samevec(F.u,times(I(-1),G.u))))return true;
 if(close(p.out,q.out,rr)||close(p.out,q.low,rr)||close(p.low,q.out,rr)||close(p.low,q.low,rr))return true;
 // Shared turning line has positive normal forces on opposing transverse sides.
 auto precise=[](V a,V b){for(int i=0;i<3;i++){a[i].l=std::max(a[i].l,b[i].l);a[i].h=std::min(a[i].h,b[i].h);}return a;};
 V foot=precise(F.p,G.p),U=F.u;V bin=cross(U,foot);
 auto normal=[&](Axis a){return dif(dif(foot,a.p),times(dot(foot,a.u),a.u));};
 if((dot(normal(p.out),bin)*dot(normal(q.out),bin)).l>0)return true;
 return false;
}
void match(I R,Chain a,Chain b,int h,int depth,int limit){
 ++nodes;maxdep=std::max(maxdep,depth);
 if(different(a,b,h,sq(R)))return;
 if(depth>=limit){bad++;return;}
 ll width=0;int cind=0,index=0;Chain* which=nullptr;
 for(auto c:{&a,&b}){int j=0;for(auto v:{c->cell.a,c->cell.b,c->angle}){
  if(v.h-v.l>width){width=v.h-v.l;which=c;index=j;}j++;}}
 auto& v=index==2?which->angle:(index==1?which->cell.b:which->cell.a);I old=v;
 for(int k=0;k<2;k++){
  v=sub(old,k,2);
  if(index<2&&!pairpose(anchor(R,which->cell.a,1,1),anchor(R,which->cell.b,-1,which->cell.s),which->cell.p))continue;
  Chain next;if(!makechain(R,which->cell,which->angle,which->quadrant,next))continue;
  if(which==&a)match(R,next,b,h,depth+1,limit);else match(R,a,next,h,depth+1,limit);
 }
}
void check_turning_band(int part){
 constexpr int parts=32,n=20,nt=24,limit=20;
 I R=sub(I(fl(765*Q,1000),ce(790*Q,1000)),part,parts);auto bank0=bank(R,n,false);
 std::vector<Chain> cs;I unit(0,Q);
 for(auto c:bank0)for(int t=0;t<nt;t++)for(int quad=0;quad<4;quad++){
  Chain C;if(makechain(R,c,sub(unit,t,nt),quad,C))cs.push_back(C);
 }

 const int words=(cs.size()+63)/64;constexpr int countbins=20;
 auto bucket=[](ll v){return std::clamp(int(fl((v+Q)*countbins,2*Q)),0,countbins-1);};
 using Bits=std::vector<uint64_t>;
 for(int h=0;h<4;h++){
   std::vector<Bits> bins(6*countbins,Bits(words,0));
   for(int j=0;j<int(cs.size());j++){
      Axis G=cs[j].end;flip(G,h);
      for(int k=0;k<6;k++){
         I z=k<3?G.p[k]:G.u[k-3];
         for(int b=bucket(z.l);b<=bucket(z.h);b++)bins[k*countbins+b][j/64]|=1ULL<<(j%64);
      }
   }
   for(int i=0;i<int(cs.size());i++){
     Bits ps(words,~0ULL),up(words,~0ULL),un(words,~0ULL),tmp(words);
     auto select=[&](Bits& keep,I z,int k){
       std::fill(tmp.begin(),tmp.end(),0);
       for(int b=bucket(z.l);b<=bucket(z.h);b++)for(int w=i/64;w<words;w++)tmp[w]|=bins[k*countbins+b][w];
       for(int w=i/64;w<words;w++)keep[w]&=tmp[w];
     };
     for(int k=0;k<3;k++){
       select(ps,cs[i].end.p[k],k);select(up,cs[i].end.u[k],k+3);
       select(un,-cs[i].end.u[k],k+3);
     }
     for(int w=i/64;w<words;w++){
       uint64_t v=ps[w]&(up[w]|un[w]);if(w==i/64)v&=(~uint64_t(0)<<(i%64));
       while(v){int j=64*w+__builtin_ctzll(v);v&=v-1;
        match(R,cs[i],cs[j],h,0,limit);}
     }
   }
 }
}
int main(int argc,char**argv){
 if(argc>2)return 2;
 int first=0,stop=32;
 if(argc==2){
   char *end;long value=std::strtol(argv[1],&end,10);
   if(*end || value<0 || value>=32)return 2;
   first=int(value);stop=first+1;
 }
 for(int part=first;part<stop;part++)check_turning_band(part);
 std::printf("Bands %d through %d: %llu boxes, depth %d, %llu unresolved.\n",
             first,stop-1,(unsigned long long)nodes,maxdep,(unsigned long long)bad);
 return bool(bad);
}
