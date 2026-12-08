#include "filtered_functions.hpp"
int main() {
    std::string row;
    long long accepted=0, initial=0, final_supports=0;
    std::cout<<"contact_mask,support_mask,nonturn_vertex_mask\n";
    while(std::getline(std::cin,row)) {
        int n,e; char c;Mask graph;
        std::istringstream fields(row);fields>>n>>c>>graph>>c>>e;
        if(n!=9) continue;
        for(Mask sub=graph;sub;sub=(sub-1)&graph) {
            if(!plausible(sub)) continue;
            int degree[9]={}; Mask adj[9]={},two=0,active=0;
            for(int j=1;j<9;++j)for(int i=0;i<j;++i)if(sub&edge(i,j)){
                ++degree[i];++degree[j];adj[i]|=Mask(1)<<j;adj[j]|=Mask(1)<<i;
            }
            for(int i=0;i<9;++i) {
                if(degree[i]) active|=Mask(1)<<i;
                if(degree[i]==2) two|=Mask(1)<<i;
            }
            ++accepted;
            initial+=Mask(1)<<__builtin_popcountll(two);
            std::vector<Mask> keep;
            turning_assignment_possible(sub,graph,degree,adj,two,active,&keep);
            if(!keep.empty()) ++final_supports;
            for(Mask mask:keep)std::cout<<graph<<','<<sub<<','<<mask<<'\n';
        }
    }
    std::cerr<<"initial supports "<<accepted<<", raw assignments "<<initial
             <<", surviving supports "<<final_supports<<"\n";
    return 0;
}
