# One-angle metric scan for three parallel axes

Use the common-isolated-foot theorem, and shrink the two other feet symmetrically to angular spacing 45 degrees. Rotate so their angles are 0 and 45 degrees. In the split case the remaining foot's angle is z=phi+22.5 degrees, where phi measures the offset from their midpoint. Reflection and spacing give z<=202.5 degrees and z>=45 degrees+2 asin(d)>144 degrees. In the no-split case a prior cap argument reduces the test to exactly 0,45,90 degrees. The two contracted feet lie on the same side of every outsider in their common-normal coordinate. A split thus isolates only the third foot.

The grid parameter N covers horizontal azimuth by N intervals, signed contact phase by N/2 intervals, and direction tilt by N/4 intervals, using the normalized frame and compatibility tests in the four-parallel proof. For the variable third angle, base bins are centered at 11.25 times j degrees for j=13 through 18, with radius 5.625 degrees; each is subdivided into 64 intervals. Bin 13 covers extra values below the stated necessary limit. A clipped variant drops only subintervals lying wholly below 144 degrees. Bin 18's upper half may likewise be omitted. The fixed no-split case is designated j=8 and has the exact third angle of 90 degrees. Both other anchors are exact in every run.

Within each base subinterval the common projected height y must lie above or below each anchor by at least 153/200. The admissible comparisons are either all of one sign or two equal signs on the first two anchors and the opposite sign on the third. For j=8 require the first possibility, and for j>=13 require at least one member of the candidate clique to allow the second. A 64-bit mask per pose tracks admissibility and a second mask tracks the split test; every accepted clique must have a common base subinterval in which all conditions could hold. During search a proper coloring of the current candidate graph bounds its clique number. All trigonometric enclosures, pose-corner and bilinear scalar tests are as in the four-axis proof. The target is six outside cells, with no assumption on their relative directions.

In core mode the solver marks every pose-cell index that appears in a surviving six-clique. It can skip a partial search when its chosen path and all its possible continuation cells are already marked. This makes the reported number of witnessed cliques a lower bound and leaves the set of marked cells complete. A finer grid with twice the N contains each possible pose in one of eight subcells of its coarse covering. Thus it is sufficient to test only children of the marked pose cells. An alternative search seeds the clique with a required splitting cell; the common-mask condition makes the seeded version exhaustive also.

The direct N=96 run excludes j=17 and 18. The following replay excludes j=16.
```sh
g++ -O3 -std=c++17 verify_oneangle_seed.cpp -o verify_oneangle_seed -lgmpxx -lgmp
./verify_oneangle_seed 64 16 core > oneangle_seed64_16.dat
./verify_oneangle_seed 128 16 core oneangle_seed64_16.dat > oneangle_seed128_16.dat
```

With the same executable, replay bins 17 and 18 directly:

```sh
./verify_oneangle_seed 96 17 general > oneangle_seed96_17.csv
./verify_oneangle_seed 96 18 general > oneangle_seed96_18.csv
```

Both have result code 0. Thus the split branch is excluded for phi from 151.875 to 180 degrees inclusive. Remaining bins and the fixed case are not certified by these rows.
