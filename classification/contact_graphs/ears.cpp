#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using Mask=std::uint64_t;
Mask edge(int i,int j){
 if(i>j)std::swap(i,j);
 return Mask(1)<<(j*(j-1)/2+i);
}
bool minimal(int n,Mask graph){
 Mask covered=0;int stop=(1<<(n-1));
 for(int set=1;set<stop;++set){
  Mask crossing=0;
  for(int j=1;j<n;++j)for(int i=0;i<j;++i)
   if(((set>>i)^(set>>j))&1)crossing|=edge(i,j);
  auto c=crossing&graph;int count=__builtin_popcountll(c);
  if(count<2)return false;
  if(count==2)covered|=c;
 }
 return covered==graph;
}
Mask canonical(int n,Mask graph){
 std::array<std::vector<int>,10> groups;
 for(int i=0;i<n;++i){int degree=0;for(int j=0;j<n;++j)if(i!=j&&(graph&edge(i,j)))++degree;groups[degree].push_back(i);}
 std::vector<int> order;for(auto& g:groups)order.insert(order.end(),g.begin(),g.end());
 Mask best=~Mask(0);
 auto visit=[&](auto&& self,int degree,int first)->void{
  while(degree<10&&groups[degree].empty())++degree;
  if(degree==10){
   Mask code=0;
   for(int j=1;j<n;++j)for(int i=0;i<j;++i)if(graph&edge(order[i],order[j]))code|=edge(i,j);
   best=std::min(best,code);return;
  }
  int end=first+groups[degree].size();auto l=order.begin()+first,r=order.begin()+end;
  do{self(self,degree+1,end);}while(std::next_permutation(l,r));
 };
 visit(visit,0,0);return best;
}
int main(){
 std::array<std::set<Mask>,10> layers;layers[1].insert(0);
 for(int n=1;n<=9;++n){
  for(Mask graph:layers[n]){
   if(n>=3)std::cout<<n<<','<<graph<<','<<__builtin_popcountll(graph)<<'\n';
   for(int added=1;n+added<=9;++added)for(int i=0;i<n;++i)for(int j=i;j<n;++j){
    if(i==j&&added==1)continue;
    Mask candidate=graph|edge(i,n)|edge(j,n+added-1);
    for(int k=1;k<added;++k)candidate|=edge(n+k-1,n+k);
    if(minimal(n+added,candidate))layers[n+added].insert(canonical(n+added,candidate));
   }
  }
 }
 return 0;
}
