// The interval-line primitive and the integer certificate are shared with the
// seven-horizontal-axis proof. Its stand-alone driver is unused here.
#define main seven_axes_driver
#include "../../classification/geometry/verify_seven.cpp"
#undef main
#include <string>

// This optional floating-point shortcut only declines a proposed exclusion.
bool interval_conflict(const Line& a,const Line& b){
 Vec ab=a.p-b.p;
 double k=dot(a.u,b.u),det=1-k*k;
 double slack=0.76502-double(a.ep+b.ep)/double(Q);
 if(slack<=0)return false;
 if(det>1e-8){
  double s=dot(ab,a.u),t=dot(ab,b.u);
  if((dot(ab,ab)-slack*slack)*det>s*s-2*k*s*t+t*t)return false;
 }
 return conflict(a,b);
}
Line meridian(Cell a,Cell t,int side){
 Line line=horizontal(a,t,side);
 I radius=std::min(Q,std::abs(trig(t.m).s)+2);
 line.ep=t.r+ceilProduct(a.r,radius)+12;
 return line;
}
Line outsider(Cell a,Cell g,Cell b){
 Line line=build(a,g,b);
 auto B=trig(b.m),G=trig(g.m);
 I proj=std::min(Q,std::abs(G.c)+std::abs(mul(G.s,B.c))+8);
 line.ep=ceilProduct(a.r,proj)+g.r+ceilProduct(b.r,std::min(Q,std::abs(G.s)+2))+32;
 line.eu=ceilProduct(a.r,std::min(Q,std::abs(B.s)+2))+b.r+32;
 return line;
}
struct Anchor {
 Cell a, t, h;
 bool wide;
 int side;
 std::vector<Line> lines() const {
  std::vector<Line> ls;
  ls.push_back(meridian(a,plus(t,{-h.m,h.r}),side));
  ls.push_back(meridian(a,plus(t,h),side));
  if (!wide) ls.push_back(meridian(a,t,side));
  return ls;
 }
 I height_bound() const {
  I theta=std::max(I(0),std::abs(t.m)-t.r)+std::max(I(0),h.m-h.r);
  return trig(theta).c+2;
 }
};
struct Options {
 Anchor group;
 std::vector<Line> lines;
 std::vector<int> poses;
};
std::vector<Options> make_groups(int na,int nt,int side,int wide,bool otherwide){
 // Narrow pairs contain the tested central arc. Wide pairs retain both endpoints.
 std::vector<Options> out;
 const mpq_class tilt=wide?mpq_class(54,1000):(otherwide?mpq_class(88,1000):mpq_class(529,1000));
 for(int i=0;i<na;i++)for(int j=0;j<(wide?1:nt);j++){
  Cell h=wide?segment(mpq_class(869,1000),mpq_class(921,1000),0,1):Cell{39269*Q/100000,0};
  Anchor g={segment(0,mpq_class(22,7),i,na),segment(-tilt,tilt,j,wide?1:nt),h,(bool)wide,side};
  out.push_back({g,g.lines(),{}});
 }
 return out;
}
bool sees_group(const Line &l,const std::vector<Line>&ls){
 for(const auto &b:ls)if(interval_conflict(l,b))return false;
 return true;
}
struct Candidate {Pose q;Line l;};
std::uint32_t pose_id(Pose p){
 static std::map<std::array<I,6>,std::uint32_t> boxes;
 const auto key=std::array<I,6>{p.a.m,p.a.r,p.g.m,p.g.r,p.b.m,p.b.r};
 if(boxes.size()>1000000000)throw std::runtime_error("pose index overflow");
 return boxes.try_emplace(key,static_cast<std::uint32_t>(boxes.size()+1)).first->second;
}
struct PNode{
 Pose q; Line l; std::uint32_t id; int parent=-1;
 PNode(Pose p,Line line):q(p),l(line),id(pose_id(p)){}
};
bool pose_conflict(const PNode &a,const PNode &b){
 constexpr unsigned bits=22;
 static std::vector<std::uint64_t> memo(1u<<bits);
 const std::uint64_t key=(std::uint64_t(std::min(a.id,b.id))<<32)|std::max(a.id,b.id);
 const std::uint64_t mixed=key^(key>>28);
 auto &entry=memo[(mixed*std::uint64_t{11400714819323198485ull})>>(64-bits)];
 if(entry>>1==key)return entry&1;
 const bool bad=interval_conflict(a.l,b.l);
 entry=(key<<1)|bad;
 return bad;
}
using CandidateSet=std::vector<PNode>;
using Anchors=std::array<Cell,8>;
unsigned long long checkedDomains=0, expandedPoseSets=0;
int recursionHigh=0;
std::array<Cell,2> bisect(Cell c){
 I h=(c.r+1)/2;
 return {Cell{c.m-c.r+h,h},Cell{c.m+c.r-h,h}};
}
using PairGraph=std::vector<Bits>;
// Reflecting in the horizontal plane interchanges two narrow extreme
// groups. A half-turn about the vertical axis flips both signed meridian offsets.
bool height_possible(const Anchors& z,bool wa,bool wc){
 if(z[1].m+z[1].r<0)return false;
 if(!wa&&!wc && std::max(I(0),std::abs(z[4].m)-z[4].r)>z[1].m+z[1].r)return false;
 Anchor a={z[0],z[1],z[2],wa,-1},c={z[3],z[4],z[5],wc,1};
 const I below=a.height_bound(),above=c.height_bound();
 if(200*(below+above)<306*Q)return false;
 for(int j:{6,7}){
  const Cell b=z[j];I lo=trig(b.m-b.r).s-2,hi=trig(b.m+b.r).s+2;
  if(200*(below+hi)<153*Q||200*(above-lo)<153*Q)return false;
 }
 return true;
}
bool contract_heights(Anchors& z,bool wa,bool wc){
 if(!height_possible(z,wa,wc))return false;
 for(int i:{1,4,2,5,6,7}){
  while(z[i].r>Q/150){
   const Cell original=z[i];auto halves=bisect(original);
   z[i]=halves[0];bool keep0=height_possible(z,wa,wc);
   z[i]=halves[1];bool keep1=height_possible(z,wa,wc);
   if(!keep0&&!keep1)return false;
   if(keep0&&keep1){z[i]=original;break;}
   z[i]=halves[keep0?0:1];
  }
 }
 return true;
}
bool graph_cover(const CandidateSet& input,Anchors z,bool wa,bool wc,int depth,
                 const PairGraph* inherited=nullptr,bool same_boxes=false){
 checkedDomains++;recursionHigh=std::max(recursionHigh,depth);
 if(!contract_heights(z,wa,wc))return true;
 Anchor a={z[0],z[1],z[2],wa,-1},c={z[3],z[4],z[5],wc,1};
 I al=a.height_bound(),cl=c.height_bound();
 if(200*(al+cl)<306*Q)return true;
 std::vector<Line> ls=a.lines();auto cs=c.lines();ls.insert(ls.end(),cs.begin(),cs.end());
 for(int j=6;j<=7;j++){
  const Cell b=z[j];I lo=trig(b.m-b.r).s-2,hi=trig(b.m+b.r).s+2;
  if(200*(al+hi)<153*Q||200*(cl-lo)<153*Q)return true;
  ls.push_back(middle(b,j==6?1:-1));
 }
 CandidateSet nodes;
 for(auto &p:input)if(sees_group(p.l,ls))nodes.push_back(p);
 int size=nodes.size();if(size<3)return true;
 std::vector<Bits> adj(size,Bits((size+63)/64));std::vector<bool> live(size);
 PairGraph supported(size,Bits((size+63)/64));
 for(int i=0;i<size;i++)for(int j=0;j<i;j++){
  if(inherited){
   const int a=nodes[i].parent,b=nodes[j].parent;
   if(a<b)throw std::logic_error("parent order");
   if(a==b || !((*inherited)[a][b/64] & (std::uint64_t{1}<<(b%64))))continue;
  }
  if(!same_boxes && pose_conflict(nodes[i],nodes[j]))continue;
  auto flag=std::uint64_t{1}<<(j%64);
  adj[i][j/64]|=flag;
  for(int w=0;w<=j/64;w++){
   auto bits=adj[i][w]&adj[j][w];
   if(bits){
    supported[i][j/64]|=flag;
    supported[i][w]|=bits;
    supported[j][w]|=bits;
    live[i]=live[j]=true;
   }
  }
 }
 for(int i=0;i<size;i++){
  for(int w=0;w<=i/64;w++){
   auto bits=supported[i][w];
   while(bits){live[64*w+__builtin_ctzll(bits)]=true;bits&=bits-1;}
  }
 }
 CandidateSet survivors;
 for(int i=0;i<size;i++)if(live[i]){nodes[i].parent=i;survivors.push_back(nodes[i]);}
 if(survivors.empty())return true;
 if(depth>=65){std::cerr<<"Unresolved domain with "<<survivors.size()<<" poses"<<std::endl;return false;}
 int k=0;for(int i=1;i<8;i++)if(z[i].r>z[k].r)k=i;
 auto &first=survivors.front().q;I radii[]={first.a.r,first.g.r,first.b.r};
 int t=std::max_element(radii,radii+3)-radii;
 if(z[k].r>=radii[t]){
  auto halves=bisect(z[k]);for(auto h:halves){z[k]=h;if(!graph_cover(survivors,z,wa,wc,depth+1,&supported,true))return false;}
  return true;
 }
 ++expandedPoseSets;
 CandidateSet next;next.reserve(2*survivors.size());
 for(auto &p:survivors){
  std::array<Cell,3> angles={p.q.a,p.q.g,p.q.b};
  for(auto h:bisect(angles[t])){
   angles[t]=h;Pose q={angles[0],angles[1],angles[2]};
   next.push_back({q,outsider(q.a,q.g,q.b)});next.back().parent=p.parent;
  }
 }
 return graph_cover(next,z,wa,wc,depth+1,&supported,false);
}
int main(int argc,char**argv){
 if(argc!=8 && argc!=10) {std::cerr<<"usage: verify grid azimuth offsets middle wideA wideC file_index [first_A last_A_exclusive]\n";return 1;}
 int n=std::stoi(argv[1]),na=std::stoi(argv[2]),nt=std::stoi(argv[3]),nm=std::stoi(argv[4]);
 int wa=std::stoi(argv[5]),wc=std::stoi(argv[6]), mid=std::stoi(argv[7]);
 if(n<8||na<1||nt<1||nm<1||wa<0||wc<wa||wc>1||mid<0||mid>=nm*nm)return 1;
 if(wa&&wc){std::cout<<"PASS wide/wide by the height inequality"<<std::endl;return 0;}
 auto A=make_groups(na,nt,-1,wa,wc),C=make_groups(na,nt,1,wc,wa);
 auto bt=[nm,wc](int i){return segment(mpq_class(-160,1000),wc?mpq_class(-122,1000):mpq_class(160,1000),i,nm);};
 Cell bp=bt(mid/nm),bn=bt(mid%nm);
 Line mp=middle(bp,1),mn=middle(bn,-1);
 std::vector<Candidate> nodes;
 for(int i=0;i<2*n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++){
  Pose q={segment(mpq_class(-22,7),mpq_class(22,7),i,2*n),segment(mpq_class(-11,7),mpq_class(11,7),j,n),segment(0,mpq_class(22,7),k,n)};
  Line l=outsider(q.a,q.g,q.b);
  if(!certify(l,l,0,0))throw std::runtime_error("cell diameter");
  if(interval_conflict(l,mp)||interval_conflict(l,mn))continue;
  bool okA=false,okC=false;
  for(auto &g:A)if(sees_group(l,g.lines)){okA=true;break;}
  if(!okA)continue;
  for(auto &g:C)if(sees_group(l,g.lines)){okC=true;break;}
  if(!okC)continue;
  int index=nodes.size();nodes.push_back({q,l});
  for(auto &g:A)if(sees_group(l,g.lines))g.poses.push_back(index);
  for(auto &g:C)if(sees_group(l,g.lines))g.poses.push_back(index);
 }
 int start=argc==10?std::stoi(argv[8]):0,end=argc==10?std::stoi(argv[9]):A.size();
 if(start<0||end<start||end>int(A.size()))return 1;

 std::cout<<"nodes "<<nodes.size()<<" anchors "<<A.size()<<" "<<C.size()<<std::endl;
 for(int ai=start;ai<end;ai++)for(auto &c:C){
  auto &a=A[ai];std::vector<int> allowed;
  std::set_intersection(a.poses.begin(),a.poses.end(),c.poses.begin(),c.poses.end(),std::back_inserter(allowed));
  Anchors z={a.group.a,a.group.t,a.group.h,c.group.a,c.group.t,c.group.h,bp,bn};
  CandidateSet list;for(auto id:allowed)list.push_back({nodes[id].q,nodes[id].l});
  if(!graph_cover(list,z,wa,wc,0))return 2;
 }
 std::cout<<"PASS "<<wa<<" "<<wc<<" "<<mid<<" "<<start<<" "<<end<<" poses "<<nodes.size()<<" domains "<<checkedDomains<<" expansions "<<expandedPoseSets<<" depth "<<recursionHigh<<std::endl;
}
