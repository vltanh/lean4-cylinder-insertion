# Counts of segregating and splitting lines outside a parallel triple

With the pre-existing one-isolate and six-outsider angle results, any split triple A may be normalized with its feet at angles 0°,45°,z. The only possible bins are 13, 14 and 15. An outsider is segregated when all three A feet lie on the same side of its projected axial line. Otherwise it splits A by isolating z. The sign of the tangency foot's vertical coordinate distinguishes the two sides of A's transverse plane. In the pose chart it is the sign of −sin(g), since the inclination b satisfies 0<b<π for any outsider. A splitter cannot have sin(g)=0.

The program splitcounts.cpp records for each outsider pose cell all anchor-subinterval indices for which its projected height could segregate. Building its exact distance-compatibility graph only on this subdomain, it tests for cliques of five (mode all5), or for four with the same sign of g (mode same4). A horizontal reflection permits use of g≥0 in this second case. At grid 96, every one of the three bins has no 5-clique of segregated outsiders and no 4-clique of same-side segregated outsiders. In particular every split arrangement has at least two splitters. At grid 128, bin 15 has no 4-clique of segregated outsiders of either side.

The segregator-count test additionally uses the analytic signed Plücker numerator and common-normal length inequalities proved in the existing four-splitter certificate. It divides by the larger of the two positive horizontal direction sines and tests 16 outward closed subintervals of their ratio for near-vertical poses. For parallel nonvertical outsider directions, the true common-normal length is zero, and no strict ratio contradiction is possible. The designated-pair test uses close-point and convex-hull Plücker tests without dividing by these horizontal direction sines.

The earlier four-splitter theorem shows that at most two splitters can lie on each side. Thus there are two possibilities, after reflecting across the horizontal plane if needed.

1. Designate two splitters with phase g>0. Each remaining line with g>0 must segregate. The other two or more segregating outsiders can occur on either side.
2. Exactly two splitters occur, with opposite signs of g. All four other outsiders must segregate.

For each designated pair of compatible pose cells intersect their split masks. Test the four other cells against both designated cells and all of their own mutual pairs. The four cells must have a common possible anchor index with the designated pair and at least two must segregate at that index. In the opposite-side case all four must segregate. In each of the three bins the same-side possibility has zero surviving configurations at level 128 after the level 64 doublet-of-cells core. Opposite-side pairs are impossible already in bin 15, since it requires four segregating outsiders.

Here the designated cell pair represents two arbitrary lines. Each member has independent angle, phase and tilt coordinates. The hierarchy saves each possible designated pair and all the specific singleton cells occurring in one of its possible four-cliques, then tests only their descendants. This is the same logical pruning used in the exact parallel-doublet case, with full independent coordinates for the designated pair.

~~~sh
g++ -O3 -std=c++17 splitcounts.cpp -lgmpxx -lgmp -o splitcounts
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp splitpair.cpp -lgmpxx -lgmp -o splitpair
for j in 13 14 15; do
  ./splitcounts 96 "$j" all5 > "seg96_${j}_all5.log"
  ./splitcounts 96 "$j" same4 > "seg96_${j}_same4.log"
  OMP_NUM_THREADS=2 ./splitpair 64 "$j" "sp64_${j}_same.dat" same > "sp64_${j}_same.log"
  OMP_NUM_THREADS=2 ./splitpair 128 "$j" "sp128_${j}_same.dat" same "sp64_${j}_same.dat" > "sp128_${j}_same.log"
done
./splitcounts 128 15 all4 > seg128_15_all4.log
~~~

### Completion of the opposite-side case

For a positive and a negative splitter, the other four cells all have to segregate. The coarse search saves each candidate splitter cell pair together with its participating segregating cells. Only children of the specific saved pair and its own singleton cells can extend it. The three successive meshes give the following counts.

| Bin | Grid 64 retained splitter pairs | Grid 128 retained pairs | Grid 256 retained pairs |
|---|---:|---:|---:|
| 13 | 6,670 | 32 | 0 |
| 14 | 10,429 | 76 | 0 |

~~~sh
for j in 13 14; do
  OMP_NUM_THREADS=2 ./splitpair 64 "$j" "sp64_${j}_opposite.dat" opposite > "sp64_${j}_opposite.log"
  OMP_NUM_THREADS=2 ./splitpair 128 "$j" "sp128_${j}_opposite.dat" opposite "sp64_${j}_opposite.dat" > "sp128_${j}_opposite.log"
  OMP_NUM_THREADS=2 ./splitpair 256 "$j" "sp256_${j}_opposite.dat" opposite "sp128_${j}_opposite.dat" > "sp256_${j}_opposite.log"
done
~~~

All possible splitter counts and sign distributions under the normalization are now exhausted. In any nine-line arrangement having a parallel triple, every external line must segregate from that triple, and the three feet can be replaced by the fixed compact 45°-spaced triple.
