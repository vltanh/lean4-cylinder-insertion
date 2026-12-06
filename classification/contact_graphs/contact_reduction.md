# Eliminating bridges in the graph of contacting direction classes

Let finitely many unoriented lines tangent to the same unit sphere have pairwise distances at least a prescribed positive δ. Contract the parallel classes. Join two classes when some axial pair, one from each, has distance exactly δ. Then either a feasible arrangement with a coarser direction partition exists, or there is a feasible representative of the present partition whose contracted contact graph is connected and has no bridges.

For a cut having no contact across it, rotate all the lines on one side about the sphere center, keeping the other side fixed. Choose a path of rotations ending with a cross-pair at distance below δ. Such rotations exist because the sphere's rotation group can send a tangency foot onto another line's foot while making the two directions distinct. At the start every cross-pair is nonparallel. One can avoid the finitely many codimension-two loci of parallel cross-directions on the rotation path (each is a union of circles in SO(3)); alternatively any feasible encounter with such a locus already gives a coarser partition. The first loss of feasibility gives a new contact. Every previous contact was internal to one side.

If just one contacting class pair crosses the cut, take a unit common normal e to these two distinct directions. Rigidly rotate all lines on one side about the axis through the sphere center in direction e. Until the distinguished directions become parallel, e is still their common normal. For each cross-pair of lines from those two distinguished classes, its distance is the absolute difference of the foot projections on e, which the motion preserves. Continue toward a rotation taking one distinguished direction to the other. If feasibility persists to that orientation, the direction partition coarsens. Otherwise take the last feasible point of the initial feasible portion of this path. The set of feasible arrangements is closed because line-distance is an infimum of continuous point-to-point distances, hence upper semicontinuous. A parallel cross-direction at this feasible point gives a coarser partition. In the complementary case all cross-directions are nonparallel and the distances are continuous in a neighborhood. Some other class pair must attain δ there, since the distinguished pair retains all its original distances. Thus a different crossing edge is gained and all old contact edges are preserved. There are finitely many class pairs, so these operations give the asserted alternative after finitely many steps. One can always move the side of the cut opposite any prescribed fixed class. In particular the minimum contact degree in the contracted graph is at least two.

## The application with one parallel triple

Fix its vertical feet at 0°,45°,W, where [0,W] is the component allowed by every outside projected line and 90°≤W<135°. Any exterior line in a feasible configuration allows the entire arc: its three foot projections segregate, their common side is the lower-projection one, and the complementary open cap is longer than 135°. Therefore a contact with a vertical foot can occur only at 0° or W.

Distinct outsiders can always be chosen to attain the two endpoints. If U attains both, rotate all outsiders together about the horizontal normal n of U's projected line. Its parameters (a,g) are fixed and its inclination b can be taken to 0; its projected line, and both endpoint contacts, persist until this limit. All pair distances among outsiders stay constant. A feasible limiting state with U vertical would contradict the already excluded four-parallel class. If a different outsider becomes vertical at a feasible point, this gives the same contradiction. By closedness and local continuity as above, before the endpoint some other outsider must encounter δ from a vertical foot. This occurs at one of the two endpoints; U still furnishes the other.

Starting from two such observers, eliminate zero- or one-edge cuts while keeping the vertical class fixed. When the moving side contains an endpoint observer, the cut already contains its contact edge to the vertical class. If this is the unique crossing edge, its normal is that observer's horizontal projection normal, and preserving all distances on the distinguished pair preserves that observer's endpoint incidence. A second endpoint observer on the moving side would already give a second crossing edge. Thus both endpoint observers can be retained. A feasible direction coarsening here either contains four parallels or the triple together with an external parallel pair, both already excluded. In this stratum the strengthened representative therefore exists unconditionally.

If precisely two distinct outsiders touch the parallel triple, its removal from the bridgeless graph leaves all six outsiders connected: any component of the remainder must have at least two distinct edges back to the parallel class. If the resulting six-vertex graph has just five edges, it is a tree in which only the two endpoint observers can be leaves. Hence it is a path with these two endpoints.

## The minimal spanning graphs

Delete an edge whenever its deletion preserves connectedness and the absence of a bridge. The final spanning graph has these two properties and is minimal for them. A two-edge-connected graph has an ear construction from a single vertex: if a vertex of a connected subgraph is incident to an unvisited part, that component must have a second edge back to the subgraph or the unique attachment edge is a bridge. Inside the component, connect the two attachments by a simple path, allowing both attachment edges to meet the same vertex. Appending this path and its two attachment edges preserves two-edge-connectivity. The argument starts at a single vertex; when both ends coincide in a simple graph a closed ear has at least two new internal vertices. Continue until all vertices have been added. If the final graph is edge-minimal there can be no omitted edge, and each intermediate graph must itself be minimal: a deletable edge of an intermediate graph remains deletable after adding the later ears. This proves completeness of the generator in ears.cpp.

A simple graph is bridgeless and connected exactly when every nontrivial vertex cut has at least two crossing edges. Such a graph is minimal exactly when each edge belongs to a cut with precisely two crossing edges. The verifier checks these conditions without any graph libraries. To identify isomorphic graphs, it tries all labelings in order of increasing degree and takes the smallest adjacency bit mask. Bit j(j−1)/2+i records edge i,j with i<j.

| Direction classes | Minimal spanning graphs |
|---:|---:|
| 3 | 1 |
| 4 | 1 |
| 5 | 3 |
| 6 | 4 |
| 7 | 11 |
| 8 | 23 |
| 9 | 63 |

With nine distinct axes the 63 graphs have 9, 10, 11, 12, 13 or 14 edges, with multiplicities 1, 7, 27, 24, 3 and 1. They cover the configurations after the geometric reduction. A contact graph may contain more than one of the listed spanning graphs. These counts are independent of sign and do not represent decisions of the original metric cells. In a grouped configuration a class edge means at least one of the corresponding axis pairs contacts.

~~~sh
g++ -std=c++17 -O3 ears.cpp -o ears
./ears > replay.csv
cmp replay.csv spanning_graphs.csv
~~~

For each nine-direction covering graph, contact_systems.py emits an exact bounded real-algebraic feasibility problem. Its index is the zero-based row among the 63 nine-vertex rows of spanning_graphs.csv. The code fixes a vertex of maximum degree as the reference and orients the other eight lines so that each signed reference product has the same sign. This gives the Y=v, Z=1−v chart of ../cases/compact_formula.md with 0<v<1 since all pairs are nonparallel. All nonreference pair signs are free. On graph edges the signed-distance-square inequality is an equality. Every pair retains both its original inequalities and a strict nonparallel test. For example, run python contact_systems.py 0 to print the first formula.
