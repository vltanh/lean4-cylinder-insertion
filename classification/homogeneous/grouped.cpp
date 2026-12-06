#include "variants.hpp"
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
int main(int argc,char**argv){
 if(argc!=2)return 2;int pairs=std::stoi(argv[1]);if(pairs<0||pairs>4)return 2;
 std::vector<twist_test::Bits> groups;
 for(int i=0;i<pairs;++i)groups.push_back(twist_test::edge(2*i,2*i+1));
 std::string line;std::getline(std::cin,line);std::cout<<line<<'\n';
 while(std::getline(std::cin,line)){
  auto cut=line.find(',');auto mask=std::stoull(line.substr(cut+1));
  if(!twist_test::some_variant(mask,groups))std::cout<<line<<'\n';
 }
}
