# Three parallel pairs and three singletons

The six distinct direction classes have multiplicities $2,2,2,1,1,1$. We test the sign classes at the eight-cylinder ring separation $d=2\sin(\pi/8)$. The four-doublets proof in the adjacent directory gives the projection-balance inequalities, their extension to a smaller support, and the rigid perturbation that makes all direction triples independent while retaining clearance above $153/200$ and preserving the required block signs and foot spacings. Each four- and five-direction support of the present six-direction configuration satisfies those same inequalities. The original six-group classification still determines the upper bounds on the dot product of the two feet of each doublet, including when the group responsible for that bound has been left out of a smaller support.

The code takes each candidate grouping and both coherent sign representations from the original projected-sign generator. A signed cross-block is either constant, or its sign depends on the endpoint of exactly one doublet. Accordingly it can be encoded by its type (constant, first group varies, second group varies) and one sign. Reversing the endpoints of a doublet toggles the sign precisely on the blocks where its two rows differ. Reversing the direction orientation of a group toggles its incident blocks. Global reversal of all cross-block signs leaves the feasibility question invariant. In the physical orientation enumeration this follows by reflection of space; for a linear projection system it also follows by negating every foot-projection variable. Group relabeling preserves all tests. The program reduces equivalent bit patterns by Gaussian elimination over the binary field while retaining group-width types and labels. For the fixed linear systems, switching a group is disabled since the signs of a dependency have already been incorporated.

## The shared three-direction determinant signs

Write $\chi(a,b,c)$ for the sign of the determinant of three oriented unit group directions in increasing label order, extended to all orders by antisymmetry. All 20 signs are nonzero after the admissible small perturbation. Reversing these 20 signs simultaneously preserves the tests, so one can fix one of them. The Grassmann–Plücker relation with common index $a$ and four other indices $b,c,d,e$ requires both signs among

$$\chi(a,b,c)\chi(a,d,e),\qquad -\chi(a,b,d)\chi(a,c,e),\qquad \chi(a,b,e)\chi(a,c,d).$$

Enumerating the sign choices and these necessary identities leaves 11,904 possibilities. Only necessity is used.

Every four-set $Q=\{q_0,q_1,q_2,q_3\}$, in increasing order, has a dependence with signs $(-1)^j\chi(Q\setminus\{q_j\})$. Global negation of that dependence has no effect on the linear tests. For either of the two other directions $h$, both extensions of these signs to $Q\cup\{h\}$ are required. Indeed the four vectors in $Q$ span three-space. One can add a small positive or negative coefficient at $h$ and compensate within $Q$ while preserving all four of its nonzero signs. Consequently every determinant choice must pass the four-direction projection system and both five-direction extensions at each of its 15 four-sets. All four-sets must use the same assignment of the 20 determinant signs.

The exact integer checker confirms 215 Farkas contradictions. Intersecting their exclusions with the 11,904 candidate sign choices leaves no determinant choice for any grouping in 27 of the 1,024 original sign classes. The remaining 997 classes stay open. The final CSV lists each branch with 0 for an exclusion, and none of the 1 entries is a physical witness.

## Replay

From this directory run the commands below. All Python computations here use the standard library. The 56,454 grouped masks reduce to 22,582 distinct labeled-sign data sets up to the stated equivalences. Combinatorial reduction and integer checks can be regenerated independently.

```sh
g++ -O3 -std=c++17 forms.cpp -o forms
./forms < ../../chirality/mirror-classes.txt > forms.csv
g++ -O3 -std=c++17 shapes.cpp -o shapes
./shapes 3
python verify.py
g++ -O3 -std=c++17 decision.cpp -o decision
./decision verified_ids.txt
```

## Angular constraints on the six direction classes

For a fixed candidate sign assignment to the 20 triple determinants, every group sees its other five directions through five directed common normals in its transverse plane. The directions of these five normals and their antipodes have a known cyclic order, as the oriented planar determinant of $u_i\times u_j$ and $u_i\times u_k$ has sign $\chi(i,j,k)$. Allow arbitrary ordered arc lengths for the ten rays, with antipodal rays exactly 180 degrees apart. Each of the nine contact feet is on the transverse circle of its own group. Enumerate its possible closed angular sectors. Within a sector, the angle to any of the ten normals is affine in the foot position and the ray coordinates. The formula imposes the existing 45-, 99-, and 152-degree doublet lower bounds on both circular arcs between its endpoints.

The unsigned inner angles of the spherical triangle formed by any triple of group directions have sum at least 180 degrees. Reorienting one of its directions supplements the two other angles, so each sum of two angles less the third is at most 180 degrees. The triangle's angles are precisely the angles between its appropriately signed outgoing common normals, hence linear expressions in the ray coordinates. These four inequalities are imposed on every triple.

For every pair of feet in different groups, let $a,b$ denote their angles to the signed facing normals. The positive distance assumption requires $\cos a+\cos b\ge153/200$. The existing integer cosine upper bounds give rational upper bounds on $ka+lb$ by subdividing the two angles into integer-degree intervals. The additional symmetric bound $a+b\le135.1$ follows from the exact Taylor check in angular.py. The resulting finite disjunction of rational linear inequalities uses only necessary conditions for a configuration. Each reported unsatisfiable system is replayed with an exact linear-real-arithmetic solver.
 
Compile and replay from this directory after generating forms.csv and the canonical shape table with the commands above.

```sh
python verify.py
python verify_angles.py
g++ -O3 -std=c++17 decision_angle.cpp -o decision_angle
./decision_angle verified_ids.txt angular_verified.csv
```

The decision program tests every assignment to the 20 determinant signs surviving the common-index Grassmann–Plücker checks. Within each grouping it intersects the conditions from every four-direction circuit with the angular exclusions for the exact same determinant assignment. An impossibility decision for a sign class requires every assignment in every grouping to fail. The three_pairs_final.csv table records the combined results.
