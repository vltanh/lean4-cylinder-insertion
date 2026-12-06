# Enumerating the possible inverse-conflict graphs

Consider nine tangent lines with distinct directions and original separation at least $153/200$. Draw a conflict edge $ij$ when the distance from line $i$ to the reflection of line $j$ through the origin is strictly below $3/4$. This gives a simple undirected graph. The [geometric certificates](proof.md) impose four conditions.

* Every four vertices contain a conflict edge.
* Two vertices without a conflict edge have at most four common neighbors in the complementary graph.
* Every vertex set has at least as many distinct conflict neighbors as members, by applying Hall’s theorem to the lines and their reflected copies. A neighbor may itself belong to the set.
* The number of conflict edges is between eleven and 34, inclusive.

The [enumerator](inverse_graphs.py) adds one vertex at a time and keeps the new vertex only when it attains the maximum degree. Any graph can be constructed in this order by deleting a maximum-degree vertex recursively. The four-vertex and common-neighbor conditions hold in all induced subgraphs, and the Hall and edge-count conditions are applied at nine vertices. At each size the enumerator canonicalizes by refining vertex classes according to neighbor counts, then breaking remaining ties in all possible ways. When two vertices have identical neighbors apart from each other, a transposition interchanges them while preserving the graph, so one branch suffices.

The [rotation-kernel exclusions](proof.md) also rule out both ten-conflict graphs that satisfy the first three conditions. With at most twelve conflicts the counts are

| Conflict edges | Possible unlabeled graphs |
| ---: | ---: |
| 11 | 9 |
| 12 | 34 |

Run `python3 inverse_graphs.py` here for this table, or add `--masks` to emit the representatives. The bit for $i<j$ is at position $j(j-1)/2+i$. These graphs satisfy the listed necessary conditions. Their realization by tangent lines remains open.
