# Excluding every configuration containing eight homogeneous lines

For oriented axes let u_i be the direction, p_i be the unit perpendicular foot and m_i = p_i × u_i. Write W_ij=m_i·u_j+m_j·u_i. A set of skew lines is homogeneous if reversing individual orientations can make the signs of all W_ij identical. Reflection interchanges positive and negative. A subset of eight is homogeneous if and only if the products of the three edge signs over its 56 triangles all agree. Indeed, choose orientations from the edges to a fixed vertex to obtain the common required sign everywhere. This test is invariant under switching, relabeling and reflection.

For a nine-axis insertion, no homogeneous set of eight can occur, even among the signs of sufficiently small twists of parallel bundles. Here is the exact certificate and the limiting argument.

## Nonconvex directions

Eight coherently positive skew directions lie in an open hemisphere. A nonnegative dependence summing to zero would give a positive linear combination of their W_ij equal to zero. Gnomonic projection allows an affine order type for the directions. For every one of the 3,314 nonconvex simple order types of eight planar points the moment bearing inequalities are infeasible already at s=153/200. The angle construction, pair facets, all local angular cut choices, rational enclosures, and exact Farkas test are described in bearing_proof.md. The data files in proofs contain one or more nonnegative integer combinations for each order. A separate checker reconstructs their inequalities and verifies that these combinations cover every possible cut. The orientation tables were obtained from Günter Rote's NumPSLA program. Their exhaustiveness can be checked independently with the included elementary enumeration.

## Independent proof that the list is exhaustive

Start with a labeled positively oriented triangle. On adding one point, enumerate one sign for its orientation with each pair of old points. For each quadruple the signs of the alternating three-by-three minors in its affine dependence cannot all agree: the homogeneous affine vectors have last coordinate 1. For any distinguished index a and four other distinct indices b,c,d,e, the three terms of the Grassmann–Plücker identity

$$[abc][ade]-[abd][ace]+[abe][acd]=0$$

cannot all have the same sign after including the minus sign. These tests discard only impossible extensions. The ordering around a hull vertex is a transitive tournament on the other points. Conversely, in a real order type a transitive tournament of rays puts them in one half-plane and gives a hull vertex. Distinct tournament ranks zero through n−2 determine the full ordering; a tournament with all ranks distinct is transitive by successively removing its degree-zero vertex. Encode the orientations of triples not containing the root in that radial order, since all triples from the root now have their signs fixed. Minimize over roots and reflection. Equality of encodings implies equality of all labeled triples up to relabeling and reflection. This is also safe for any extra abstract orders admitted by the necessary tests. Starting with one representative per code therefore preserves every realizable extension. The generator obtains 2, 3, 16, 135 and 3,315 canonical codes on four through eight points. It checks that every generated eight-point code occurs exactly once in orient8.txt.

## Convex directions and parallel limits

For a cycle around eight distinct convex oriented directions on the unit sphere, let A be its spherical area and δ_i the exterior angle. Write h_ij for the tangent unit vector at u_i toward u_j. The positive distances on consecutive edges equal m_i·h_ij + m_j·h_ji. Consequently their average is at most

$$\frac18\sum_i \|h_{i,i-1}+h_{i,i+1}\|
=\frac{2}{8}\sum_i\sin(\delta_i/2)
\le 2\sin\big((2\pi-A)/16\big).$$

The last step uses concavity of sine and the spherical excess formula. For positive area this is strictly less than the insertion threshold d=2 sin(π/8).

For a parallel group oriented along u, perturb each direction to cos(t)u+sin(t)(p_i×u) while fixing its foot p_i. One can choose either sign of t separately for each group. The cross product between two perturbed directions in that group has first-order term proportional to p_j−p_i, which is nonzero by clearance. The distance of this pair therefore converges to its full original chord, and reversing t changes every internal Plücker sign. Cross-group signs and distances vary continuously because the original directions differ. One may then generically perturb all directions and transport their moments for each nonzero t by a sufficiently small rotation, preserving the current skew signs and making every triple determinant nonzero. At t→0 the clearance is at least d−o(1). The same generic perturbation applies when all the original axes have distinct directions.

Suppose some such stable sign variant contains a homogeneous eight. Orient those eight coherently, using a reflection if necessary, and take a subsequence with the same finite choice of orientations. Because d>s, all sufficiently late terms must be convex by the 3,314 nonconvex certificates. Among the eight limiting directions, three are linearly independent: geometry/seven_directions.md rules out any seven axes of a nine-line insertion lying in a single direction plane. The convex hemispherical hull contains the spherical triangle of those three directions. Its area is bounded away from zero along the subsequence. For example the absolute determinant in the numerator of the half-area atan2 formula stays bounded below and the denominator 1+u·v+v·w+w·u is at most four. Hence the convex-cycle estimate gives a fixed deficit below d. This contradicts convergence of the clearances to at least d. Nongeneric triples, initially parallel pairs and equality at the insertion threshold are covered.

The ordinary nine-line canonical labels containing a homogeneous eight are 0, 165, 717, 972 and 1023. The independent choice of twist per parallel group also excludes some additional grouped assignments: toggle all internal edges of each chosen group, leave cross edges fixed, and apply the same eight-subset test to each resulting sign pattern. A single forbidden variant excludes that grouping. The projection generator applies this to each individual grouping in its remaining rows. The additional grouped-mask replays intersect the same condition with the doublet certificates before projecting to the original sign class.

## Replay

~~~sh
g++ -O3 -std=c++17 complete.cpp -o complete
./complete orient8.txt
python check.py orient8.txt proofs --all-nonconvex
~~~

The Python checker requires NumPy. It reconstructs all integer constraints without an optimization solver. The upstream source for the original table is [NumPSLA](https://github.com/guenterrote/NumPSLA).

The completed check covers 23,523,290 assignments by 348,824 integer combinations. The five full-sign exclusions are independent of any choice of oriented-projective realization. Run python replay_groups.py to repeat the combination with the ordered-doublet calculations, with their individual verifiers' dependencies installed. The separate combine_tables.py replays the three two-, three-, and four-doublet joins directly using grouped_decisions.csv from each individual verifier.

For comparison, relaxed.json gives eight nonparallel axes with exactly one negative pair. Run python check.py as above for the homogeneous theorem. The separate file check_one_defect.py verifies the eight-axis example has every clearance above 0.765344 using rational frames. This example shows that extending the nonconvex proof to every sign pattern at the auxiliary threshold 153/200 would require additional hypotheses involving the ninth axis.
