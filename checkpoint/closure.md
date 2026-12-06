# Exact finite decision problem and closure criterion

For each axis choose a unit direction \(u_i\) and a unit perpendicular foot \(p_i\). Let
\[
 B_{ij}=(p_i-p_j)\cdot(u_i\times u_j),\qquad q=2-\sqrt{2}.
\]
The normalized clearance condition for every pair is exactly
\[
 B_{ij}^2\ge q(1-(u_i\cdot u_j)^2),\qquad \|p_i-p_j\|^2\ge q.
\]
For nonparallel axes the first inequality gives the squared common-normal distance; the second is then redundant. For parallel axes the second gives their distance. Equality must be allowed.

For skew pairs, record the sign of \(B_{ij}\). For a parallel class, coorient its directions to a common \(u\) and use the eventual signs under the positive twist \(u_i(t)=\cos(t)u+\sin(t)(p_i\times u)\), leaving each foot fixed. Each internal pair has first-order cross product proportional to \(p_j-p_i\), so its eventual sign is negative under this coorientation, and its distance converges to the original chord. Distinct classes have stable cross-class signs. This assigns the parallel configurations a sign label without treating a zero Pluecker product as a nonzero one. A proof for a parallel cell must respect its intrinsic twist convention and all compatible group placements and orientations.

On nine vertices, switching signs incident to selected vertices gives a unique Eulerian graph on the labeled vertex set: switching the set of odd-degree vertices clears all odd degrees, and the only switches preserving parity are empty and full. Every unlabeled even-degree graph on nine vertices comes from an arbitrary graph on eight vertices by joining the ninth vertex to its odd-degree vertices. Canonicalization over vertex permutations gives 2,038 classes; complementing models reflection. There are 10 self-complementary classes, hence 1,024 representatives up to reflection. The included enumerator reproduces the original sorted canonical masks.

Every possible configuration has one of the 30 partitions of nine by parallel multiplicity and an associated sign class. A partition/sign label is not a single realization: all continuous geometries and all compatible relative labelings must be covered. The ledger is an exhaustive cover; counting its entries is not a proof of their infeasibility.

## What constitutes closure

* Verify exhaustiveness of the canonicalization and parallel-label convention.
* Prove every one of the 30,720 cells infeasible, including boundary configurations, or exhibit a verified witness for one cell.
* Check that all existing exclusion certificates apply to the actual cell and replay successfully. A solver timeout or numerical failure is not an exclusion.
* Combine the result for n=8 with the literature for the other ring sizes. Lean verification is a separate formalization obligation.

The 3,997 open entries in this snapshot are the entire remaining mathematical case list according to the local classification, conditional on validity of its earlier exclusions. No claim of completed proof is made.
