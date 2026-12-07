# Four parallel axes

Let d = 2 sin(pi/8) and tau = 153/200 < d. Four vertical tangent axes have contact points on the equator with pairwise angular separations at least pi/4. This certificate tests five further axes, each nonvertical, with no restriction on their mutual directions. It applies to all multiplicity partitions with largest class four. Larger classes have separate exclusions.

## Four-anchor cover

Take angle zero immediately after a largest vacant gap. By reflection place the shorter of the two adjacent gaps first. The remaining three angles are covered by closed bins centered at 2 pi times a/32, b/32, c/32 and of radius pi/32. In doubled bin units, the first and last angular coordinates are fixed and the other three can deviate by one. The program rejects a bin triple only for a contradiction to an accumulated pi/4 spacing, to maximality of the last gap, or to the chosen order of its two neighboring gaps. There are 250 covering triples. Each free angle bin is subdivided into four, giving 64 sub-boxes per triple. Each outsider's pose box stores the subset of the 64 in which it might fit.

For a nonvertical outsider, choose the azimuth of a horizontal common normal n to make its projected contact height nonnegative. Write h=z cross n. With an orientation of the axis chosen suitably,

u = h sin(b) + z cos(b),
p = n cos(g) + (h cos(b) - z sin(b)) sin(g),

where b is in [0,pi] and g in [-pi/2,pi/2]. The azimuth is covered by N intervals, g by N/2, b by N/4. For a vertical anchor at angle theta the pair distance is exactly |cos(theta-azimuth)-cos(g)|. For each of eight subdivisions of the azimuth interval and each anchor, enclose cos(theta-azimuth) in [l,h]. Possible y=cos(g) must satisfy y <= h-tau or y >= l+tau for every anchor. Test the endpoints of these closed inequalities and the two endpoints of the enclosing y interval. The resulting mask over-approximates the compatible anchor sub-boxes.

## Testing two outsider cells

Let Q=2^26 and D=2^16. Trigonometric mids are evaluated with rational Taylor polynomials through degree 32, then rounded to the integer Q scale. On the arguments used, all have absolute value at most 4 and the next-term Lagrange bound is below 1/Q. Each stored sine and cosine therefore has error below 2/Q. Floor and ceiling error allowances appear explicitly in the code. A first edge filter proposes real line parameters s,t, rounds each to the D lattice, and verifies an upper bound on the resulting point-to-point distance by integer arithmetic. It bounds displacement in each cell by the angular radii times the corresponding rotation speeds.

Two further edge filters are available.

1. For fixed s, the point p+s u is a function on three angle intervals. Its second derivatives with respect to the three individual variables have norm bounds sqrt(1+s^2), 1, sqrt(1+s^2), respectively in azimuth, g and b. Successive linear interpolation in the three variables puts it within one half the sum of the corresponding radius-squared times these bounds of a convex combination of its eight corner values. The estimate follows by applying the scalar interval interpolation error after projection to each unit vector. For two cells the difference is approximated by a convex combination of the 64 corner differences. If all 64 lengths plus the two error bounds are strictly below tau, the boxes conflict. The code bounds sqrt(1+s^2) by 1+|s|. It adds 100/Q times this bound for midpoint-vector, trigonometric and corner-angle rounding.

2. Let m=p cross u=n sin(g)-(h cos(b)-z sin(b)) cos(g). For a pair test D0 = u1 dot m2 + u2 dot m1 and C = u1 dot u2. The strict inequality (200 D0)^2 + (153 C)^2 < 153^2 implies pair distance below tau. The two scalars are jointly affine in each of five separate sine/cosine pairs, namely relative azimuth and each line's two other angles. For an angular interval of radius r<1 the unit arc lies in the triangle formed by its endpoints and (1+r^2) times its midpoint unit vector. This contains the endpoint tangents' intersection since cos(r) >= 1-r^2/2 and (1+r^2)cos(r) >= 1. Multi-affine interpolation and convexity reduce the test to 3^5 triangle-vertex combinations. Rounding the two dot products on the Q^2 scale incurs less than 600Q: each component vector formula has at most three products of trig entries bounded in magnitude by 1+r^2, with r <= 0.1 in these runs, and the trig entries' error is below 4/Q including the outward midpoint multiplication. The explicit allowance in each absolute dot product covers this error.

The tests certify only strict exclusions; a failure leaves an edge in the compatibility graph, including for near-parallel or parallel outsiders. A whole pose cell is internally conflicting, as checked separately at s=t=0. Any possible set of five therefore produces five distinct mutually compatible cells with a nonzero common anchor mask. A greedy proper coloring bounds the remaining clique size in each recursive search call. The core mode enumerates all five-cliques in increasing vertex order, checks the common mask, and records every pose-cell index appearing in one. Doubling N splits each pose interval into two. Every feasible solution at the finer grid has a covering parent clique, so restricting the fine search to children of the recorded coarse cells preserves completeness.

## Verification runs

At N=96 the 250 anchor boxes leave two candidate boxes, (4,8,12) and (4,13,16). A direct search at N=128 excludes (4,13,16). For (4,8,12) the N=96 graph has 12,960 initially admitted vertices. Its 536 five-cliques with a common anchor sub-box use 366 distinct vertices. At N=192 their children have no five-clique. Thus all 250 covering boxes are excluded. The conclusion applies even when the other five axes contain parallel pairs.

Replay with a C++17 compiler and GMP development headers and libraries:

```sh
g++ -O3 -std=c++17 verify_quadruple.cpp -o verify_quadruple -lgmpxx -lgmp
./verify_quadruple 96 general > quadruple96_all.csv
./verify_quadruple 128 general 4 13 16 > quadruple128_41316.csv
./verify_quadruple 96 core 4 8 12 > quadruple96_core.dat
./verify_quadruple 192 general 4 8 12 quadruple96_core.dat > quadruple192_4812.csv
```

The core run deliberately reports 536 candidate cliques. The final run eliminates all children of their vertices. Output code 1 in a CSV row means a possible clique survived that particular grid. Code 0 excludes the box.
