// Enumerate spanning subgraph templates for the inverse-conflict graph.
// The canonical code has bit j*(j-1)/2+i for the edge i<j.
// This file requires a C++17 compiler and has no external dependencies.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_set>
using Graph = std::array<int,9>;
using Code = uint64_t;
int pop(int x){ return __builtin_popcount(static_cast<unsigned>(x)); }
Code encode(const Graph& graph, const std::vector<int>& perm) {
    Code bits=0;
    for (unsigned j=0;j<perm.size();++j)
        for(unsigned i=0;i<j;++i)
            if(graph[perm[i]]&(1<<perm[j])) bits |= Code(1)<<(j*(j-1)/2+i);
    return bits;
}
Graph decode(Code code,int n) {
    Graph out{};
    for(int j=0;j<n;++j) for(int i=0;i<j;++i)
        if(code>>(j*(j-1)/2+i)&1) {out[i]|=1<<j;out[j]|=1<<i;}
    return out;
}
Code canonical(const Graph& graph,std::vector<int> cells) {
    for(;;) {
        std::vector<int> refined;
        for(int s:cells) {
            std::vector<std::pair<Code,int>> keys;
            for (int u=0;u<9;++u) if(s>>u&1) {
                Code key=0;
                for (int group:cells) key=10*key+pop(graph[u]&group);
                keys.emplace_back(key,1<<u);
            }
            std::sort(keys.begin(),keys.end());
            for (unsigned i=0;i<keys.size();++i)
                if(i && keys[i-1].first==keys[i].first) refined.back()|=keys[i].second;
                else refined.push_back(keys[i].second);
        }
        if(refined==cells)break;
        cells=refined;
    }
    std::vector<int> perm;
    for(unsigned i=0;i<cells.size();++i){
        int s=cells[i];
        if(!(s&(s-1))) {perm.push_back(__builtin_ctz(s));continue;}
        Code best=UINT64_MAX;
        int available=s;
        while(available){
            int u=__builtin_ctz(available),bit=1<<u;
            auto individual=cells;
            individual[i]=bit;
            individual.insert(individual.begin()+i+1,s^bit);
            best=std::min(best,canonical(graph,individual));
            available^=bit;
            for(int v=u+1;v<9;++v) if(available>>v&1)
                if(((graph[u]^graph[v]) & ~(bit | 1<<v))==0)available^=1<<v;
        }
        return best;
    }
    return encode(graph,perm);
}
bool avoid(const Graph& g,int n) {
    int p=n-1;
    for(int i=0;i<p;++i)if(!(g[p]>>i&1))
        for(int j=i+1;j<p;++j)if(!((g[p]|g[i])>>j&1))
            for(int k=j+1;k<p;++k)if(!((g[p]|g[i]|g[j])>>k&1))return false;
    return true;
}
bool book(const Graph& g,int n){int full=(1<<n)-1;
    for(int i=0;i<n;++i)for(int j=0;j<i;++j)if(!(g[i]>>j&1))
        if(pop(full&~(g[i]|g[j]|(1<<i)|(1<<j)))>=5)return false;
    return true;
}
bool hall(const Graph& g,int n){
    std::array<int,512> counts{};
    for(int s=1;s<1<<n;++s) {
        counts[s]=counts[s&(s-1)]|g[__builtin_ctz(s)];
        if(pop(counts[s])<pop(s))return false;
    }
    return true;
}
bool is_separate_clique_and_cycle(const Graph& graph, int edges) {
    if (edges != 11) return false;
    int four = 0, two = 0;
    for (int i = 0; i < 9; ++i) {
        int degree = pop(graph[i]);
        if (degree == 3) four |= 1 << i;
        if (degree == 2) ++two;
    }
    if (pop(four) != 4 || two != 5) return false;
    for (int i = 0; i < 9; ++i)
        if ((four >> i & 1) && graph[i] != (four ^ (1 << i))) return false;
    return true;
}
bool any_independent_four(const Graph& graph) {
    for (int i = 0; i < 9; ++i)
        for (int j = 0; j < i; ++j) {
            if (graph[i] & (1 << j)) continue;
            int common = 511 & ~(graph[i] | graph[j] | (1 << i) | (1 << j));
            while (common) {
                int v = __builtin_ctz(common);
                common &= common - 1;
                if (common & ~graph[v]) return true;
            }
        }
    return false;
}
bool meets_conditions(const Graph& graph, int edges) {
    return edges >= 11 && !is_separate_clique_and_cycle(graph, edges) &&
           !any_independent_four(graph) && book(graph, 9) && hall(graph, 9);
}
bool edge_minimal(const Graph& graph, int edges) {
    if (edges == 11) return true;
    for (int j = 0; j < 9; ++j)
        for (int i = 0; i < j; ++i) {
            if (!(graph[j] & (1 << i))) continue;
            auto child = graph;
            child[i] ^= 1 << j;
            child[j] ^= 1 << i;
            if (meets_conditions(child, edges - 1)) return false;
        }
    return true;
}
int main() {
    const int cap = 36;
    std::unordered_set<Code> last{0};
    for(int n=2;n<=9;++n) {
        std::unordered_set<Code> next;
        for(auto prev:last) {
            const auto base=decode(prev,n-1);
            int used=__builtin_popcountll(prev);
            for(int s=0;s<1<<(n-1);++s) {
                if(used+pop(s)>cap)continue;
                Graph g=base; g[n-1]=s;
                for(int i=0;i<n-1;++i) if(s>>i&1)g[i]|=1<<(n-1);
                // Only construct the new vertex as a maximum-degree vertex.
                bool max=true;
                for(int i=0;i<n-1;++i)if(pop(g[i])>pop(s))max=false;
                if(!max||!avoid(g,n)||!book(g,n)||(n==9&&!hall(g,n)))continue;
                next.insert(canonical(g,{(1<<n)-1}));
            }
        }
        last=std::move(next);
        std::cerr<<n<<" "<<last.size()<<std::endl;
    }
    std::vector<Code> rows(last.begin(),last.end());std::sort(rows.begin(),rows.end());
    int total = 0, minimal = 0;
    for (Code code : rows) {
        int edges = __builtin_popcountll(code);
        auto graph = decode(code, 9);
        if (edges < 11 || edges > 34 || is_separate_clique_and_cycle(graph, edges)) continue;
        ++total;
        if (edge_minimal(graph, edges)) {
            ++minimal;
            std::cout << edges << " " << code << "\n";
        }
    }
    std::cerr << "eligible " << total << " minimal " << minimal << "\n";
}
