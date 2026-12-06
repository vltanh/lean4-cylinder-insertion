// Build the contact cover for a representative maximizing its number of contacts.
#define main original_ear_generator
#include "../../classification/contact_graphs/ears.cpp"
#undef main
#include "../contact-cover/support_filter.hpp"
#include <sstream>
#include <string>

using Adjacency = std::array<Mask,9>;
int count(Mask set) { return __builtin_popcountll(set); }
int first(Mask set) { return __builtin_ctzll(set); }
Mask vertex(int i) { return Mask(1)<<i; }
Adjacency adjacency(Mask edges) {
    Adjacency a{};
    for (int j=1; j<9; ++j) for (int i=0; i<j; ++i) if (edges & edge(i,j)) {
        a[i] |= vertex(j);
        a[j] |= vertex(i);
    }
    return a;
}
bool connected(const Adjacency& a, Mask vertices) {
    Mask reached = 0, next = vertices & -vertices;
    while (next) {
        reached |= next;
        Mask adjacent = 0;
        for (Mask pending=next; pending; pending &= pending-1) adjacent |= a[first(pending)];
        next = adjacent & vertices & ~reached;
    }
    return reached == vertices;
}
bool possible_support(Mask support, Mask graph) {
    const Adjacency adj = adjacency(support);
    Mask active = 0, lows = 0;
    int degree[9]{};
    for (int i=0; i<9; ++i) {
        degree[i] = count(adj[i]);
        if (degree[i]==1) return false;
        if (degree[i]) active |= vertex(i);
        if (degree[i]==2) lows |= vertex(i);
    }
    if (count(active)<5 || count(active & ~lows)<3) return false;
    for (int i=0; i<9; ++i) if (active & vertex(i)) {
        if ((lows & vertex(i)) && (lows & adj[i])) return false;
        if (!connected(adj,active & ~vertex(i))) return false;
    }

    // Two common degree-two neighbors would both turn, hence share two foot contacts.
    for (int i=0; i<9; ++i) for (int j=i+1; j<9; ++j)
        if (count(lows & adj[i] & adj[j])>1) return false;

    std::vector<Mask> assignments;
    turning_assignment_possible(support,graph,degree,adj.data(),lows,active,&assignments);
    if (assignments.empty()) return false;
    Mask must_turn = 0;
    for (Mask pending=lows; pending; pending &= pending-1) {
        int i = first(pending);
        Mask neighbors = adj[i];
        Mask cut = edge(i,first(neighbors)) | edge(i,first(neighbors & (neighbors-1)));
        if (!connected(adjacency(graph & ~cut),(Mask(1)<<9)-1)) must_turn |= vertex(i);
    }
    for (Mask nonturn : assignments) {
        if (nonturn & must_turn) continue;
        Mask turning = lows & ~nonturn;
        bool fits = true;
        for (Mask neighbors : adj) if (count(neighbors & turning)>3) fits = false;
        if (fits) return true;
    }
    return false;
}
bool contains_support(Mask graph) {
    for (Mask sub=graph; sub; sub=(sub-1)&graph)
        if (possible_support(sub,graph)) return true;
    return false;
}
bool contains_retained_graph(Mask graph,const std::set<Mask>& smaller) {
    for (Mask sub=(graph-1)&graph; sub; sub=(sub-1)&graph) {
        if (count(sub)<9) continue;
        auto a = adjacency(sub);
        if (std::any_of(a.begin(),a.end(),[](Mask neighbors){return count(neighbors)<2;})) continue;
        if (smaller.count(canonical(9,sub))) return true;
    }
    return false;
}
int main() {
    std::array<std::set<Mask>,37> candidates;
    std::string row;
    while (std::getline(std::cin,row)) {
        std::istringstream fields(row);
        int n, edges; Mask graph; char comma;
        if (!(fields >> n >> comma >> graph >> comma >> edges) || edges!=count(graph)) return 1;
        if (n==9) candidates[edges].insert(graph);
    }
    std::set<Mask> retained;
    for (int m=9; m<=36; ++m) for (Mask graph : candidates[m]) {
        if (contains_support(graph)) {
            if (!contains_retained_graph(graph,retained)) {
                retained.insert(graph);
                std::cout << "9," << graph << ',' << m << '\n';
            }
        } else if (m<36) {
            for (int j=1; j<9; ++j) for (int i=0; i<j; ++i) if (!(graph & edge(i,j)))
                candidates[m+1].insert(canonical(9,graph | edge(i,j)));
        }
    }
}
