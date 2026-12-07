// Replay the two trivalent torque conditions on the five-axis support.
// The enumeration uses the same turning-vertex geometry and interval primitives.
#define main marked_pair_replay
#include "marked_pairs.cpp"
#undef main

V torque(Axis a,Axis b){
  I k=dot(a.u,b.u),h=dot(a.p,b.u),j=dot(b.p,a.u);
  return dif(times(h+k*j,a.u),times(j+k*h,b.u));
}
std::vector<V> stable_torques(const Axis&a,const Axis&b,I R){
 I k=dot(a.u,b.u);if(ab(k).l<Q/2)return {torque(a,b)};
 V M=cross(a.u,a.p);
 I X=dot(a.p,b.p),Y=dot(M,b.p),dx=X-I(1),dy=Y,ds=sq(dx)+sq(dy);
 I H=dot(a.p,b.u),J=dot(M,b.u);
 I rho=rt(sq(H)+sq(J)), rr=sq(R), gap=ds-rr;
 if(ds.l<Q/4)return {torque(a,b)};if(gap.h<0)return {};
 I r=rt(gap),den=iv(ds);std::vector<V> result;
 for(int sign:{1,-1})for(int half:{1,-1}){
   I v=half==1?r:-r,d=sign==1?R:-R;
   I e=(v*dx+d*dy)*den,g=(v*dy-d*dx)*den;
   e.l=std::max(e.l,-Q);e.h=std::min(e.h,Q);g.l=std::max(g.l,-Q);g.h=std::min(g.h,Q);
   if(e.h<e.l||g.h<g.l||!overlap(e*rho,H)||!overlap(g*rho,J))continue;
   I m=e*X+g*Y-sq(k)*e;
   result.push_back(add(times(m,add(times(e,a.p),times(g,M))),times(k*H,a.u)));
 }
 return result;
}
bool rejects_wings(const Pair&a,const Pair&b,I rr){
 if(!touches(a.out,b.out,rr))return true;
 if(close(a.low,b.low,rr)||close(a.out,b.low,rr)||close(a.low,b.out,rr))return true;
 Axis root{{I(1),I(0),I(0)},{I(0),I(0),I(1)}};
 V ab=torque(root,a.out),bd=torque(a.out,b.out);
 if(!overlap(dot(cross(ab,a.low.u),bd),I(0)))return true;
 auto t1=stable_torques(root,a.out,rt(rr)),t2=stable_torques(a.out,b.out,rt(rr));
 auto t3=stable_torques(root,b.out,rt(rr));
 for(auto x:t1)for(auto y:t2)if(overlap(dot(cross(x,a.low.u),y),I(0)))
  for(auto z:t3)if(overlap(dot(cross(z,b.low.u),y),I(0)))return false;
 return true;
}
bool rejects_nonturn(const Pair&a,const Pair&b,I rr){
 if(!touches(a.out,b.out,I(4)*rr))return true;
 if(close(a.low,b.low,rr)||close(a.out,b.low,rr)||close(a.low,b.out,rr))return true;
 Axis root{{I(1),I(0),I(0)},{I(0),I(0),I(1)}};
 auto P=a.out,U=b.out;I k=dot(P.u,U.u),A=dot(P.p,U.u),B=dot(U.p,P.u),den=norm(cross(P.u,U.u)),tw=I(2)*den;
 V point=add(times(den,add(P.p,U.p)),add(times(B+k*A,P.u),times(A+k*B,U.u)));
 if(norm(point).h<sq(tw).l)return true;
 for(auto X:{root,a.low,b.low}){
    V w=dif(point,times(tw,X.p));
    if(norm(cross(w,X.u)).h<(sq(tw)*rr).l)return true;
 }
 V ab=torque(root,a.out),bd=torque(a.out,b.out);
 if(!overlap(dot(cross(ab,a.low.u),bd),I(0)))return true;
 auto t1=stable_torques(root,a.out,rt(rr)),t2=stable_torques(a.out,b.out,I(2)*rt(rr));
 auto t3=stable_torques(root,b.out,rt(rr));
 for(auto x:t1)for(auto y:t2)if(overlap(dot(cross(x,a.low.u),y),I(0)))
  for(auto z:t3)if(overlap(dot(cross(z,b.low.u),y),I(0)))return false;
 return true;
}
bool use_nonturn=false;
void search_wings(I R,Cell a,Cell b,int sym,int depth,int limit){
 ++nodes;maxdep=std::max(maxdep,depth);
 auto other=flip(b.p,sym);
 if(use_nonturn ? rejects_nonturn(a.p,other,sq(R)) : rejects_wings(a.p,other,sq(R)))return;
 if(depth>=limit){
  if(bad++==0)std::printf("unresolved %.7f %.7f %.7f %.7f %d %d %d\n",double(a.a.l)/Q,double(a.b.l)/Q,double(b.a.l)/Q,double(b.b.l)/Q,a.s,b.s,sym);
  return;
 }
 I* largest=&a.a;Cell* owner=&a;
 for(auto t:{&a,&b})for(auto v:{&t->a,&t->b})if(v->h-v->l>largest->h-largest->l){largest=v;owner=t;}
 I old=*largest;
 for(int k=0;k<2;k++){*largest=sub(old,k,2);
   if(pairpose(anchor(R,owner->a,1,1),anchor(R,owner->b,-1,owner->s),owner->p))search_wings(R,a,b,sym,depth+1,limit);
 }
}

#ifndef CYLINDER_WINGS_NO_MAIN
int main(int argc,char**argv){
    if(argc>2)return 2;
    int first=0,stop=32;
    if(argc==2){
        char *end;long value=std::strtol(argv[1],&end,10);
        if(*end||value<0||value>=32)return 2;
        first=int(value);stop=first+1;
    }
    for(int pass=0;pass<2;pass++){
    use_nonturn=bool(pass);nodes=bad=0;maxdep=0;
    for(int i=first;i<stop;i++){
        I radius=sub(I(fl(765*Q,1000),ce(790*Q,1000)),i,32);
        auto cells=bank(radius,20,false);
        for(const auto &a:cells)for(const auto &b:cells)
            for(int symmetry=0;symmetry<4;symmetry++)search_wings(radius,a,b,symmetry,0,24);
    }
    std::printf("%s, bands %d through %d: %llu boxes, depth %d, %llu unresolved.\n", pass?"Nonturning":"Direct",
               first,stop-1,(unsigned long long)nodes,maxdep,(unsigned long long)bad);
    if(bad)return 1;
    }
    return 0;
}

#endif
