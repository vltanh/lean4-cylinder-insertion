// Replay the two parent-clearance atlas and the regular four-hub torque fiber.
#define CYLINDER_WINGS_NO_MAIN
#include "trivalent_wings.cpp"
#undef CYLINDER_WINGS_NO_MAIN
const Axis ROOT{{I(1),I(0),I(0)},{I(0),I(0),I(1)}};
struct Fixed{Axis B,F;I R,rr;};
struct Child{I z,phi;int side,quad;Axis X;V ta,tb;I sa,sb;};
Fixed anchors(I R,I a,I b,int sign){
 auto A=anchor(R,a,1,1),B=anchor(R,b,-1,sign);
 return {{{coords(A,B.p)},coords(A,B.u)}, {{A.p[0],A.m[0],A.u[0]},{A.p[2],A.m[2],A.u[2]}},R,sq(R)};
}
std::pair<I,I> circleq(I phi,int quadrant){
 auto c=[](ll v){I t(v,v);return (I(1)-sq(t))*iv(I(1)+sq(t));};
 auto s=[](ll v){I t(v,v);return I(2)*t*iv(I(1)+sq(t));};
 I a(c(phi.h).l,c(phi.l).h),b(s(phi.l).l,s(phi.h).h);
 if(quadrant&1)a=-a;if(quadrant&2)b=-b;return{a,b};
}
I clip(I a,ll lo,ll hi){return{std::max(a.l,lo),std::min(a.h,hi)};}
Axis child(I R,I z,I phi,int side,int quadrant){
 auto monotone=[](ll k){I u(k,k),v=I(1)-u;return sq(u)*iv(sq(u)+sq(v));};
 I q(monotone(z.l).l,monotone(z.h).h);
 I c=clip(-I(1)+(I(2)-R)*q,-Q,Q),t=clip(R+c,-Q,Q);
 I n=rt(I(1)-sq(c)),h=rt(I(1)-sq(t));if(side<0)n=-n;
 auto [a,b]=circleq(phi,quadrant);
 return {{t*c-h*a*n,t*n+h*a*c,h*b},{b*n,-b*c,a}};
}
I signproduct(Axis a,Axis b){return dot(dif(a.p,b.p),cross(a.u,b.u));}
bool prepare(const Fixed&f,Child &c){
 c.X=child(f.R,c.z,c.phi,c.side,c.quad);
 if(!touches(f.B,c.X,f.rr)||close(f.F,c.X,f.rr))return false;
 c.ta=torque(ROOT,c.X);c.tb=torque(f.B,c.X);c.sa=signproduct(ROOT,c.X);c.sb=signproduct(f.B,c.X); return true;
}
bool zero(I q){return q.l<=0&&q.h>=0;}
V shrink(V a){
 ll bound=0;for(auto v:a)bound=std::max(bound,std::max(v.h,-v.l));
 while(bound>2*Q){for(auto& v:a)v=I(Q/2,Q/2)*v;bound=(bound+1)/2;}return a;
}
I proddot(V a,V b,V u){return dot(a,b)-dot(a,u)*dot(b,u);}
bool eliminates(const Fixed& f,const Child&a,const Child&b){
 if(!touches(a.X,b.X,f.rr))return true;
 V U=f.F.u,ta=shrink(a.ta),tb=shrink(b.ta),qa=shrink(a.tb),qb=shrink(b.tb);
 if(!zero(dot(cross(ta,tb),U))||!zero(dot(cross(qa,qb),U)))return true;
 if((proddot(ta,tb,U)*a.sa*b.sa).l>0||(proddot(qa,qb,U)*a.sb*b.sb).l>0)return true;
 V xy=shrink(torque(a.X,b.X));
 if(!zero(dot(cross(ta,qa),xy))||!zero(dot(cross(tb,qb),xy)))return true;
 auto A1=stable_torques(ROOT,a.X,f.R),A2=stable_torques(ROOT,b.X,f.R);
 auto B1=stable_torques(f.B,a.X,f.R),B2=stable_torques(f.B,b.X,f.R);
 auto Xs=stable_torques(a.X,b.X,f.R);
 for(auto x:A1)for(auto y:A2){
  x=shrink(x);y=shrink(y);if(!zero(dot(cross(x,y),U)))continue;
  for(auto s:B1)for(auto t:B2){
   s=shrink(s);t=shrink(t);if(!zero(dot(cross(s,t),U)))continue;
   for(auto m:Xs){m=shrink(m);if(zero(dot(cross(x,s),m))&&zero(dot(cross(y,t),m)))return false;}
  }
 }
 return true;
}
void choose(const Fixed& f,Child a,Child b,int depth,int limit){
 ++nodes;maxdep=std::max(depth,maxdep);
 if(eliminates(f,a,b))return;
 if(depth>=limit){
  
  ++bad;return;
 }
 auto* selected=&a;bool phi=false;ll width=0;
 for(auto *p:{&a,&b}){if(p->z.h-p->z.l>width){width=p->z.h-p->z.l;selected=p;phi=false;}
   if(p->phi.h-p->phi.l>width){width=p->phi.h-p->phi.l;selected=p;phi=true;}}
 auto &split=phi?selected->phi:selected->z;I old=split;
 for(int k=0;k<2;k++){split=sub(old,k,2);if(prepare(f,*selected))choose(f,a,b,depth+1,limit);}
}
I range(int lo,int hi,int denominator){return {fl(lo*Q,denominator),ce(hi*Q,denominator)};}

bool insufficient_parent_clearance(I R,I a,I b,int sign){
 auto A=anchor(R,a,1,1),B=anchor(R,b,-1,sign);
 V n=cross(A.u,B.u);
 // The two closest points to the foot of F differ by R(n_A-n_B).
 if(sq(dot(dif(A.n,B.n),n)).h<norm(n).l)return true;
 return close({A.p,A.u},{B.p,B.u},sq(R));
}
void parent_grid(bool list){
 constexpr int n=64,bands=16;
 I unit(0,Q),radius=range(765,790,1000);
 for(int sign:{1,-1}){
  int squares=0,slabs=0;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   int excluded=0;
   for(int k=0;k<bands;k++){
    bool gone=insufficient_parent_clearance(sub(radius,k,bands),sub(unit,i,n),sub(unit,j,n),sign);
    if(gone)excluded++;else if(list)std::printf("open,%d,%d,%d,%d\n",sign,i,j,k);
   }
   squares+=(excluded==bands);slabs+=excluded;
  }
  std::printf("Parent sign %+d: %d/4096 full squares, %d/65536 radius slabs excluded.\n",sign,squares,slabs);
  assert(squares==(sign>0?78:462) && slabs==(sign>0?1410:7942));
 }
}
bool regular_fiber(){
 I R=range(7653,7655,10000),A=range(9174,9195,10000),B=range(6903,6924,10000);
 const int sign=-1,limit=18,n=12;
 auto f=anchors(R,A,B,sign);I unit(0,Q);std::vector<Child> cs;
 if(!close(ROOT,f.B,f.rr))for(int side:{1,-1})for(int k=0;k<4;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){
   Child X{sub(unit,i,n),sub(unit,j,n),side,k};if(prepare(f,X))cs.push_back(X);}
 for(int i=0;i<int(cs.size());i++)for(int j=i;j<int(cs.size());j++)choose(f,cs[i],cs[j],0,limit);
 std::printf("Regular fiber: %zu child cells, %llu pair boxes, depth %d, %llu unresolved.\n",cs.size(),
             (unsigned long long)nodes,maxdep,(unsigned long long)bad);
 return bad==0;
}
int main(int argc,char**argv){
 if(argc==2 && std::strcmp(argv[1],"--list-parent-survivors")==0){parent_grid(true);return 0;}
 if(argc!=1)return 2;
 parent_grid(false);return regular_fiber()?0:1;
}
