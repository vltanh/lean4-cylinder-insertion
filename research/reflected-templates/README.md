# A spanning-subgraph cover for nine tangent axes

Every hypothetical packing at the eight-ring clearance satisfies at least one of 29 systems of reflected-distance inequalities after relabeling. The cases overlap. Each prescribes 11 to 15 pairs on nine labels. The other pairs retain their original clearance constraints and their reflected distances are free. The finite graph census takes seconds. The geometric feasibility of the 29 systems remains open.

## The graph reduction

First take nine lines with distinct directions and clearance at least $153/200$. Join $i$ and $j$ when $\operatorname{dist}(L_i,-L_j)<3/4$. The four-antipodal theorem gives independence number at most three. The seven-line obstruction says a nonadjacent pair has at most four common nonneighbors. The ten-line theorem, applied to the original and reflected copies and then Hall's theorem, gives $|N(S)|\ge |S|$ for every vertex set $S$. The edge-count certificates give 11 to 34 edges inclusive. A further label-dependent kernel excludes the disjoint union of a four-clique and a five-cycle as the entire graph. The [four-antipodal proof](../four-antipodal/proof.md) gives the preceding bounds. The [exact checker](../four-antipodal/check_cycle_component.py) and its [certificate](../four-antipodal/cycle_component.json) exclude the four-clique plus five-cycle and reduce the count from 30 to 29.

Call a nine-vertex graph eligible when it meets these conditions. Between 11 and 34 edges eligibility is preserved by adding edges: independence, the bound on common nonneighbors, and Hall can only improve. The exceptional graph has exactly eleven edges and cannot be reached by a proper extension starting with eleven or more. Thus every eligible graph contains an edge-minimal eligible spanning graph. Minimality can be checked by single-edge deletions.

The C++ replayer starts with one vertex and considers every neighborhood of a new vertex. Keep extensions where the new vertex attains maximum degree. Every graph arises this way by recursively deleting a maximum-degree vertex. Independence and the common-nonneighbor constraint persist under vertex deletion. Check Hall only at order nine. Identify isomorphic graphs by equitable partition refinement and individualization. Vertices with identical neighbors outside their pair are interchangeable. Apply the remaining conditions and test every single-edge deletion.

| Required reflected pairs | Minimal spanning graphs | Signed cases | Graphs present in reference packing |
| ---: | ---: | ---: | ---: |
| 11 | 8 | 36 | 8 |
| 12 | 2 | 11 | 1 |
| 13 | 8 | 74 | 7 |
| 14 | 10 | 140 | 8 |
| 15 | 1 | 13 | 0 |
| Total | 29 | 274 | 24 |

The census has 102,505 isomorphism types after the first three tests. Applying the edge counts and the exceptional-graph exclusion leaves 102,499. Exactly 29 pass the minimality test. A certificate excluding an **exact** graph, with lower bounds on distances at its nonedges, cannot discharge a template: to do so it must exclude every supergraph.

## One common spanning factor

There is also one weaker pattern shared by all 29 graphs: a triangle and three disjoint edges covering the nine vertices. Hall supplies a permutation without fixed points following graph edges. Replace each even cycle by dimers. In any odd cycle with a chord, retain the odd cycle on the chord and its even-length path, and match the remaining vertices along the other path. The result consists of dimers and chordless odd cycles. Three odd cycles must be three triangles. If two triangles have an edge between them, match its endpoints and the remaining pair in each triangle. If no two do, the entire graph is three disjoint triangles, below the eleven-edge minimum.

For a single odd cycle the options have length 3, 5, 7 or 9. Length 3 gives the desired factor. For the others, fix the induced cycle and the outside dimers. To lack the factor, every triangle-plus-three-dimers on the nine labels must miss some edge (1,260 clauses). Every four vertices must contain an edge (126 clauses). The pure-Python checker branches on an unspecified edge and propagates singleton clauses. The length-five, seven and nine cases use 301, 13 and 1 nodes respectively. The unique exception is the disjoint four-clique and five-cycle excluded above. This establishes the factor using only Hall, independence, and the two exceptional exclusions.

For a second enumeration, fix that factor. A potentially independent four-set selects one vertex from the triangle and one endpoint from each dimer, giving exactly $3\cdot2^3=24$ four-sets. The 30 edges between groups must hit all 24. Enumerating inclusion-minimal hitting sets gives 14,212 labeled sets and 107 orbits under the 288 factor symmetries. Forgetting the distinguished factor gives 80 isomorphism types. Removing those containing another gives 25 minimal spanning graphs with 10–15 prescribed edges. Requiring at least eleven edges and repairing every five-common-nonneighbor violation, then testing containment again, independently gives the same 29 masks.

## Constraints at the exact threshold

Write $L_i=p_i+\mathbb Ru_i$ with $\|p_i\|=\|u_i\|=1$ and $p_i\perp u_i$. Let $n_{ij}=u_i\times u_j$, $q=2-\sqrt2$, and $r=3/4$. In every one of the 29 cases retain, for every pair,
$$
\|p_i-p_j\|^2\ge q,\qquad
((p_i-p_j)\cdot n_{ij})^2\ge q\|n_{ij}\|^2.
$$
For every template edge add
$$
((p_i+p_j)\cdot n_{ij})^2\le r^2\|n_{ij}\|^2.
$$
These are valid necessary conditions even when some original directions coincide. Within each parallel class coorient its direction $u$ and replace member $i$'s direction by $u_i(t)=\cos(t)u+\sin(t)(p_i\times u)$, keeping the feet fixed. For a pair in the class, $u_i(t)\times u_j(t)=t(p_j-p_i)+O(t^2)$, so its new distance tends to the original chord. Other pair distances are continuous at their nonparallel limits. Hence small $t>0$ gives distinct directions with all direct distances above $153/200$. Along a sequence tending to zero, the finite set of choices has a fixed template and labeling on a subsequence. Pass to the limit in the polynomial constraints. At a parallel pair the added inequality becomes $0\le0$. The physical reflected distance can jump there, so imposing a reflected chord bound would be unjustified. Any feasible point of one of these systems still obeys all original geometric constraints, hence is a genuine packing.

## Optional signs on prescribed pairs

For distinct directions, orient each line and let $s_{ij}$ be the sign of $(p_i-p_j)\cdot n_{ij}$. The signed scalar is unchanged under exchanging the endpoints. Reversing one oriented direction flips signs on incident edges, and negating all feet flips every sign. For fixed directions and a fixed sign choice, each template edge therefore imposes
$$
s_{ij}(p_i-p_j)\cdot n_{ij}\ \ge\sqrt{q}\|n_{ij}\|,\qquad
-r\|n_{ij}\|\le(p_i+p_j)\cdot n_{ij}\le r\|n_{ij}\|.
$$
These are linear restrictions on the feet at given directions. At parallel edges an arbitrary sign is allowed by the homogeneous inequality. To enumerate signs, set spanning forest edges positive using reversals, then quotient the remaining sign words by graph automorphisms and negation. This gives the 274 signed cases in the table. The other direct constraints still apply. The signed reduction is optional for a solver that can exploit squared constraints directly.

## Replay and geometric pilot

Run from this directory with Python 3.10+, SymPy for the geometric certificate, and a C++17 compiler.

```sh
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all minimal_graphs.cpp -o /tmp/cylinder-minimal-graphs
/tmp/cylinder-minimal-graphs > /tmp/cylinder-minimal-graphs.txt
diff -u templates.txt /tmp/cylinder-minimal-graphs.txt
python ../four-antipodal/check_cycle_component.py
python check_factor.py
python check_transversals.py
python audit_templates.py
```

To reproduce the last table column, pass `--witness /path/to/research/packing-witness/nine-refined.json` to `audit_templates.py`. It uses the packing verifier from the same directory as the input. The edge $i<j$ is bit $j(j-1)/2+i$ in each template mask. The exact rational reference packing at clearance above $0.759276791$ has a 20-edge inverse graph of mask 1568258958. It contains 24 templates. The five it misses have masks 4230566412, 16316633601, 30573871148, 31391760417 and 54128676208. The last is the unique 15-edge template. Its graph is a triangle and a hexagon with each triangle vertex joined to one opposite pair of hexagon vertices. It has thirteen inequivalent sign choices. This is a tractable first input for exact metric bounds. Presence or absence in this lower-clearance packing settles none of the 29 at the eight-ring threshold.
