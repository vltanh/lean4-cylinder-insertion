#define main original_shapes_main
#include "../geometry/three_pairs/shapes.cpp"
#undef main
int main(){
 std::map<std::string,std::set<int>> grouped;std::string line;std::getline(std::cin,line);
 while(std::getline(std::cin,line)){
  auto k=line.find(',');auto mask=std::stoull(line.substr(k+1));
  grouped[canonical(original(mask,3),true)].insert(std::stoi(line.substr(0,k)));
 }
 for(auto& p:grouped)for(int id:p.second)std::cout<<id<<','<<p.first<<'\n';
}
