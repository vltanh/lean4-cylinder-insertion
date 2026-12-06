// Add edges to each minimal bridgeless spanning graph until it can support a
// nonempty torque equilibrium passing the independent degree-two vertex test from stress.md.
#define main build_minimal_ears
#include "ears.cpp"
#undef main
#include <sstream>
#include <string>
bool plausible(Mask graph){
 int deg[9]={};Mask adj[9]={};int high=0;
 for(int i=0;i<9;++i)for(int j=i+1;j<9;++j)if(graph&edge(i,j)){
  ++deg[i];++deg[j];adj[i]|=Mask(1)<<j;adj[j]|=Mask(1)<<i;
 }
 for(int d:deg){if(d==1)return false;if(d>=3)++high;}
 if(!high)return false;
 for(int i=0;i<9;++i)if(deg[i]==2)for(int j=i+1;j<9;++j)
  if(deg[j]==2 && (adj[i]&(Mask(1)<<j)))return false;
 // A leaf block of any positive torque support balances on its own.
 // Restrict to one two-vertex-connected component of nonzero degree.
 Mask active=0, degreeTwo=0;
 for(int i=0;i<9;++i) {
  if(deg[i])active|=Mask(1)<<i;
  if(deg[i]==2)degreeTwo|=Mask(1)<<i;
 }
 if(__builtin_popcountll(active)==4 && __builtin_popcountll(graph)<6)return false;
 for(int i=0;i<9;++i)if(deg[i]) {
  Mask allowed=active^(Mask(1)<<i);
  Mask wave=allowed&(-allowed), seen=0;
  while(wave){
   seen|=wave;Mask next=0;
   for(Mask todo=wave;todo;todo&=todo-1)next|=adj[__builtin_ctzll(todo)];
   wave=next&allowed&~seen;
  }
  if(seen!=allowed)return false;
 }
 for(int i=0;i<9;++i)for(int j=i+1;j<9;++j){
  int common=__builtin_popcountll(adj[i]&adj[j]&degreeTwo);
  // Anchors at contact cannot have a coplanar third axis contacting both.
  const int limit=(adj[i]&(Mask(1)<<j)) ? 4 : 5;
  if(common>limit)return false;
 }
 return true;
}
bool has_support(Mask graph){
 for(Mask sub=graph;sub;sub=(sub-1)&graph)if(plausible(sub))return true;
 return false;
}
int main(){
 std::array<std::set<Mask>,37> next,retained;std::string row;
 while(std::getline(std::cin,row)){
  std::istringstream src(row);int n,m;Mask g;char c;src>>n>>c>>g>>c>>m;
  if(n==9)next[m].insert(g);
 }
 for(int m=9;m<36;++m){
  for(Mask graph:next[m]){
   if(has_support(graph)){retained[m].insert(graph);continue;}
   for(int j=1;j<9;++j)for(int i=0;i<j;++i)if(!(graph&edge(i,j)))
    next[m+1].insert(canonical(9,graph|edge(i,j)));
  }
 }
 // Retain the inclusion-minimal covering cases. Removing an edge from a graph
 // destroys the cover property iff no retained spanning case remains inside.
 std::set<Mask> minimalCases;
 for(int m=9;m<=36;++m)for(Mask g:retained[m]){
  bool redundant=false;
  for(Mask h=(g-1)&g;h&&!redundant;h=(h-1)&g){
   if(__builtin_popcountll(h)<10)continue;
   // A graph containing a cover member is connected, bridgeless and has no vertex of degree one or zero.
   int deg[9]={};for(int j=1;j<9;++j)for(int i=0;i<j;++i)if(h&edge(i,j)){++deg[i];++deg[j];}
   if(*std::min_element(deg,deg+9)<2)continue;
   if(minimalCases.count(canonical(9,h)))redundant=true;
  }
  if(!redundant){minimalCases.insert(g);std::cout<<9<<','<<g<<','<<m<<'\n';}
 }
 std::cerr<<"cover "<<minimalCases.size()<<'\n';
}
