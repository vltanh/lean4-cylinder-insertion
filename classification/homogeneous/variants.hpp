#pragma once
#include <algorithm>
#include <array>
#include <cstdint>
#include <unordered_map>
#include <vector>
namespace twist_test {
using Bits=std::uint64_t;
inline Bits edge(int i,int j){if(i>j)std::swap(i,j);return Bits(1)<<(j*(j-1)/2+i);}
inline bool has_homogeneous_eight(Bits signs){
 static const std::vector<std::array<Bits,4>> triangles=[](){
  std::vector<std::array<Bits,4>> table;
  for(int i=0;i<9;++i)for(int j=i+1;j<9;++j)for(int k=j+1;k<9;++k)
   table.push_back({edge(i,j)|edge(i,k)|edge(j,k),Bits(i),Bits(j),Bits(k)});
  return table;
 }();
 int count=0;int incident[9]={};
 for(auto t:triangles)if(__builtin_parityll(signs&t[0])){
  ++count;for(int q=1;q<=3;++q)++incident[t[q]];
 }
 for(int i=0;i<9;++i)if(count-incident[i]==0||count-incident[i]==56)return true;
 return false;
}
inline bool some_variant(Bits signs,const std::vector<Bits>& groups){
 static std::unordered_map<Bits,bool> cache;
 auto found=cache.find(signs);
 bool bad;
 if(found==cache.end()){bad=has_homogeneous_eight(signs);cache.emplace(signs,bad);}
 else bad=found->second;
 if(bad)return true;
 for(unsigned subset=1;subset<(1u<<groups.size());++subset){
  Bits s=signs;
  for(unsigned i=0;i<groups.size();++i)if(subset&(1u<<i))s^=groups[i];
  auto it=cache.find(s);
  if(it==cache.end()){bad=has_homogeneous_eight(s);cache.emplace(s,bad);}
  else bad=it->second;
  if(bad)return true;
 }
 return false;
}
}
