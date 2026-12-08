# Cylinder insertion around a sphere

**The eight-ring insertion problem is open.** The question is whether nine lines tangent to the unit sphere can have every pairwise distance at least \(d=2\sin(\pi/8)=\sqrt{2-\sqrt2}\). Equality counts. The regular octagon gives eight axes. An unrestricted certificate rules out ten, even at the smaller separation \(3/4\), so the maximum at \(d\) is either eight or nine. Matić, Radoičić and Spomer settled insertion for the other ring sizes. [Paper](https://arxiv.org/abs/2610.13972v2) · [Cardinality proof](research/four-antipodal/proof.md#matching-at-the-same-clearance)

Let $D_9$ denote the greatest minimum distance of nine tangent axes. The certified bounds are **$0.759276792179308157 < D_9 < 0.78437$**. The octagonal target is $0.7653668647\ldots$. A packing with 21 active pairs is a strict local maximum, even when all axes move independently modulo common rotations. Its clearance lies between $0.759276792179308$ and $0.759276792179309$. A degree-sixteen rotation kernel gives the unrestricted upper bound. [Local maximum](research/local-nine-optimum/README.md) · [Unrestricted upper bound](research/foot-distance-kernel/README.md#an-unrestricted-nine-axis-upper-bound) · [Rational packing](research/packing-witness/README.md)

The regular-orbit construction used for larger rings cannot reach the octagonal threshold in any split of nine into two coaxial orbits. Five axes close to a regular five-axis orbit leave room for at most two other axes. A regular six-axis orbit and a single arbitrary outsider already have clearance strictly below $0.733$. [Five-axis cap proof](research/five-orbit/README.md) · [Six-axis certificate and the two-orbit proof](research/rotation-orbits/README.md)

Among any three separated axes, two tangency feet are more than 75.2° apart. The seven foot-graph templates then force at least 23 of the 36 foot angles past that bound. A cap of radius $\arccos(19/25)$ contains at most two feet and forces at least 15 of the 36 angles above 81°. The angular constraints and an equatorial replacement argument exclude seventeen complete sign classes with three parallel pairs. [Triple theorem](research/foot-triples/README.md) · [Cap theorem](research/foot-triples/cap.md) · [Catalogue exclusions](research/foot-triangle-cells/README.md)

Three cyclically straddling pairs admit no seventh tangent line in a fourth direction at clearance $7653/10000$. Representing four directions by the faces of a circumscribed tetrahedron rules out the entire cycle and gives further restrictions on groups of four, five and six directions. Together with the equatorial and angular certificates, these arguments close 148 additional three-pair classes, 11 two-pair classes and 1 one-pair class. Those results leave 3,645 open cells before the half-side exclusions. [Tetrahedron proof](research/cyclic-doublets/README.md) · [Three-pair catalogue](research/foot-triangle-cells/cap_catalogue.md) · [Two-pair catalogue](research/wide-doublet-cells/README.md) · [Classes 3, 700 and 903](research/additional-doublet-cells/README.md) · [Two-pair angular certificates](research/terminal-doublet-cells/README.md) · [One-pair catalogue](research/one-doublet-cells/README.md)

A spherical cap of radius $2\arctan(61/128)>50.96^\circ$ holds at most three tangency feet. This forces each triple whose affine plane lies at least $12663/20105$ from the origin to be a triangular face of the common foot hull. A separate circle test restricts seven-foot latitude bands for 121 open one-pair classes and 122 open all-skew classes. [Four-foot cap](research/foot-triples/four_cap.md) · [Latitude-band test](research/foot-circle-signs/README.md)

In a positive circuit of four direction groups with at most two parallel pairs, exact weighted distance bounds exclude 602 of the 1,461 canonical patterns at the three catalogue width thresholds. [Four-direction certificates](research/four-direction-cells/projective.md)

Shared spherical side lengths exclude 102 further complete three-pair classes. These certificates brought the ledger to 3,543 open cells. [Half-side catalogue](research/half-side-cells/README.md)

All 1,024 sign classes exclude three parallel pairs. Any nine-axis packing at octagonal clearance therefore requires at least seven distinct unoriented directions. The combined ledger has **2,980 open primary cells**. The original determinant-order cover excludes 349 three-pair labels. Subsequent replays close 171 more. These include 91 labels with two straddled singletons, 12 with a third straddled singleton and an incoming pair, seven with nested pairs, eight with other order restrictions, and label 1007 with six negative incidences. The linked replays give the remaining exclusions by label. [Original order cover](research/order-cover/README.md) · [Two straddled singletons](research/exterior-two-singletons/README.md) · [Incoming pair](research/three-straddled-incoming/README.md) · [Cell 1007](research/negative-exterior-pairs/README.md) · [Nested pairs](research/nested-three-pair-cells/README.md) · [Eight further labels](research/three-pair-order-extension/README.md) · [Cells 573 and 749](research/three-pair-shared-orders/README.md) · [Cells 607 and 894](research/homogeneous-three-pair-cells/README.md) · [Cells 135, 449 and 858](research/three-pair-mixed-orders/README.md) · [Cells 5 and 506](research/three-pair-sign-5-506/README.md) · [Cell 8](research/three-pair-cell-eight/README.md) · [Cells 49 and 313](research/three-pair-cells-49-313/README.md) · [Cells 88 and 897](research/three-pair-sign-88-897/README.md) · [Cells 671 and 997](research/three-pair-sign-671-997/README.md) · [Cell 1014](research/three-pair-sign-1014/README.md) · [Cells 85 and 536](research/three-pair-cells-85-536/README.md) · [Cells 133 and 1006](research/three-pair-sign-133-1006/README.md) · [Cell 307](research/three-pair-cells-307/README.md) · [Cells 13 and 476](research/three-pair-cells-13-476/README.md) · [Cells 723 and 1021](research/three-pair-sign-723-1021/README.md) · [Cells 279 and 488](research/three-pair-cells-279-488/README.md) · [Cells 670 and 1011](research/three-pair-cells-670-1011/README.md) · [Cell 99](research/three-pair-cells-99/README.md) · [Cells 552 and 935](research/three-pair-sign-552-935/README.md) · [Cells 176 and 289](research/three-pair-cells-176-289/README.md) · [Cell 1013](research/three-pair-cells-1013/README.md) · [Cell 498](research/three-pair-cell-498/README.md) · [Cell 489](research/three-pair-cell-489/README.md) · [Cell 612](research/three-pair-cell-612/README.md) · [Cells 4 and 45](research/three-pair-cells-4-45/README.md) · [Cells 406 and 451](research/three-pair-sign-406-451/README.md) · [Cells 253 and 576](research/three-pair-cells-253-576/README.md) · [Cells 401 and 1016](research/three-pair-cells-401-1016/README.md) · [Cells 572 and 725](research/three-pair-cells-572-725/README.md) · [Cells 721, 934 and 970](research/three-pair-cells-721-934-970/README.md)

A separate seven-direction cover excludes 39 two-pair labels, including classes 102, 158, 201, 220, 274, 445, 497, 682, 771, 830, 891, 896, 928 and 956. In two-pair class 171, replacing a singleton by two parallel axes would create a forbidden third pair. This restriction closes all 36 remaining orders. A second replay closes class 272 using singleton replacement and a coordinate cover for a pair with feet exactly 45° apart. [Two-pair certificates](research/two-pair-refinement/README.md) · [Singleton replacement](research/singleton-replacement/README.md)

Each of the 945 open two-pair classes has a projected frame that survives the registered exclusions. The table records the placement and determinant order for each class. [Surviving two-pair frames](research/two-pair-frontier/README.md)

A parallel pair can straddle at most **five** other axes. Four straddled axes force the feet of the pair more than $124^\circ$ apart, and five force them more than $136^\circ$ apart. Two distinct parallel pairs cannot both straddle the other five axes. In classes 27 and 179 the width bounds exclude all 896 remaining determinant orders by comparing the projected midpoints of two parallel pairs with disjoint projected intervals. [Width proof](research/straddled-outsiders/width_bands.md) · [Classes 27 and 179](research/separated-pair-widths/README.md)

A parallel pair whose feet are at least 152° apart must straddle at least two of the seven outsiders. At most three straddled outsiders fit in each foot orientation. Among three in the same orientation, one direction lies within 46° of the parallel direction. If five are straddled, including a second parallel pair, the remaining two outsiders cannot form a pair with the same crossing sign at all four crossings with the pivot pair. [Six-outsider bound](research/straddled-outsiders/six_outsiders.md) · [Wide-pair exterior bound](research/straddled-outsiders/exterior_capacity.md) · [Five-outsider proof](research/straddled-outsiders/grouped_five.md)

Every plane through the origin misses at least one of the nine axis directions by more than five degrees at clearance $7653/10000$. On a circular cone, regular azimuths with independent errors of up to two degrees force minimum clearance below $3/4$, for all tangency feet and crossing signs. [Direction belts](research/direction-belt/README.md) · [Circular-cone proof](research/regular-cone/README.md)

All 1,018 open all-skew classes admit direction orders surviving the small angular catalogue. In each class, exact signed-distance bounds exclude two families with arbitrary tangency feet. Each family allows independent perturbations of the nine reference directions by a chord distance of up to $1/650000$, followed by any common invertible linear map and renormalization. For each of the 1,017 open one-pair classes, a further certificate excludes a projective family for one placement of its parallel pair, with independent direction perturbations up to $1/12800$ in chord distance. [Direction orders](research/skew-direction-controls/README.md) · [Clearance bounds](research/skew-direction-controls/dual.md) · [Projective families](research/skew-direction-controls/projective.md)

## Primary proof route

The [interval and SAT search](research/interval-sat/README.md) uses closed quaternion charts and certifies incompatible box products by exact arithmetic. A global eight-clique exclusion or an exact nine-axis witness would decide the problem. See the [proof plan](research/interval-sat/PLAN.md) for the coverage argument and acceptance conditions.

Eight rational tangent axes attain squared moment greater than 1.1021 for the proposed degree-three energy bound. Six compatible octets also pass the nine-axis pair moment tests through degree 32. Each of those octets has a neighborhood that admits no ninth axis. [Exact octet certificates](research/foot-distance-kernel/octet_obstruction.md)

Among every eight feet, one pair has dot product strictly greater than $(2\sqrt{2}-1)/7$. Among nine feet, two disjoint pairs satisfy that bound. [Square-antiprism exclusion](research/foot-distance-kernel/README.md#two-disjoint-pairs-and-the-tammes-octet)

The closest pair of feet in any putative packing has angular separation below 56.69° and direction separation below 35.42°. A bound on the seven other axes excludes pose boxes 2, 4, 7, 8 and 9. The full cover of box 7 closes all 18 of its previously retained subcells at width $1/32$. At the same width, 7 subcells close in box 1 and 14 close in box 3. Boxes 0, 1 and 3 remain open, with 68 of the previously retained 107 fine boxes. [Closest-pair refinement](research/foot-distance-kernel/anchored-moment/README.md)

One polynomial system covers those three boxes in 23 bounded geometric coordinates after eliminating the last direction. For a maximizer with nine distinct directions the contact search has 600 spanning templates. Proofs, remaining regions and reproduction commands are collected in the [alternative classifications](research/alternative-classifications.md).

## Case ledger

| Parallel pairs | Open primary cells |
| --- | ---: |
| Three | 0 |
| Two | 945 |
| One | 1,017 |
| None | 1,018 |
| **Total** | **2,980** |

The certificates exclude the sign labels listed in their respective tables for three and two parallel pairs. Each exclusion covers every assignment of the pairs and every compatible order of direction determinants. The ledger combines these certificates with the checkpoint and tracks the proof source of each exclusion. Run `python3 checkpoint/live_ledger.py` for a summary or add `--csv` for the full ledger. [Three-pair hemisphere proof](research/three-doublet-hemispheres/README.md) · [Three-pair transfer proof](research/three-doublet-transfer/README.md) · [Two-pair proof](research/two-doublet-coverage/README.md) · [Checkpoint](IMPORT_STATUS.md)

A uniform random hemisphere gives a joint distribution on all common-normal signs. Its marginals fix the probabilities of angle gaps in each transverse plane. The ten-axis bound also implies that any hypothetical nine-axis packing has a perfect matching to its centrally inverted copy using pairs closer than \(3/4\). Coupling adjacent spherical triangles through their common side lengths and bounding the projected angles of split pairs yield obstructions that apply to many direction orders. [Shared side-length proof](research/direction-area/sine_metric.md)

## Further restrictions on a counterexample

* Four antipodal pairs of tangent axes in four distinct directions have minimum clearance strictly below 0.735. [Certificate at 0.735](research/four-antipodal/separation_735.md)
* Among any four axes of distinct directions, one is less than \(3/4\) from the central inversion of another. For nine distinct directions, between eleven and 34 of the 36 pairs have reflected separation strictly below \(3/4\). A pair whose reflected separation is at least \(3/4\) has at most four common neighbors with that property. [Graph enumeration](research/four-antipodal/graph_census.md) · [Four-direction proof](research/four-antipodal/proof.md)
* Some pair of the nine directions has unoriented angle strictly below \(45^\circ\). In the rows with two or three doublets, at most one doublet has feet satisfying \(\lVert p+p'\rVert\le d-3/4\). [Direction bound](research/rotation-kernel/proof.md) · [Doublet bound](research/four-antipodal/proof.md#two-almost-antipodal-doublets)
* For every orientation of the nine directions into a common open hemisphere, their spherical convex hull has area greater than \(\pi/16\). A stronger inequality uses the hull areas of subsets with six through nine labels. [Area proof](research/direction-area/proof.md)
* Two anchors cannot share two neighbors whose contacts with both anchors occur at their tangency feet. A single anchor can have at most three such neighbors. In the all-distinct maximizer reduction, one can select a representative with at least **twelve contacts**. The spanning graph cover lists the mandatory contacts for each graph. [Proof and replay](research/shared-contacts/proof.md)

In all-skew class 874, a rational angular assignment clears every signed sine test at separation 0.766. Its triangles force the impossible side ordering \(s_{01}<s_{12}<s_{15}<s_{01}\). A parallel replacement would independently yield a forbidden parallel triple if the assignment were realizable. For the zero word, every restriction to seven labels admits an exact rational packing at clearance greater than $0.8335$. [Seven-line realizations](research/skew874-subsets/README.md) · [Nearly regular direction exclusion](research/skew874-subsets/regular_cone.md) · Class 874 remains open. [Witness and check](research/direction-area/proof.md) · [Replacement proof](research/direction-area/parallel_replacement.md)

For a parallel pair with feet exactly $45^\circ$ apart, a rational distribution on pairs of outside axes satisfies the stationary two-point rotation moment conditions for seven outside axes through degree twelve. [Moment certificate](research/octagonal-anchor-moments/README.md)

## Checking the results

The replay uses Python 3.9 or newer with assertions enabled, NumPy, SymPy, GCC with C++17 and UndefinedBehaviorSanitizer support, and the Z3 shared library. For a Z3 installation outside the system library search path, set `CYLINDER_LIBZ3` to the full path of the shared library.

Run these commands from the repository root.

```sh
python3 research/local-nine-optimum/symmetry.py
python3 research/packing-witness/verify.py
python3 research/packing-witness/verify.py research/packing-witness/nine-refined.json
python3 research/packing-witness/verify.py research/packing-witness/nine-local.json
python3 research/packing-witness/exclude_directions.py
python3 research/packing-witness/check_dual.py
python3 research/rotation-kernel/verify.py
python3 research/rotation-kernel/verify_wide.py
python3 research/foot-distance-kernel/check_degree_limit.py
python3 research/foot-distance-kernel/anchor_instances_control.py
python3 research/foot-distance-kernel/blocked_extensions.py
python3 research/four-antipodal/check_circuits.py
python3 research/four-antipodal/check_kernels.py
python3 research/four-antipodal/separation_735.py
python3 research/four-antipodal/check_ten.py
python3 research/four-antipodal/check_two.py
python3 research/four-antipodal/check_edges.py
python3 research/four-antipodal/check_ten_conflicts.py
python3 research/direction-area/verify874.py
python3 research/foot-triples/check_constants.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all research/foot-triples/check_triangle.cpp -o /tmp/cylinder-foot-triangle
/tmp/cylinder-foot-triangle
python3 research/foot-triangle-cells/replay.py --workers 4
python3 research/foot-triangle-cells/replay.py --archive cap-certificates.json --workers 4
python3 research/half-side-cells/replay.py --workers 4
python3 research/straddled-outsiders/check_exterior_capacity.py --workers 2
python3 research/straddled-outsiders/check_six.py --workers 2
python3 research/straddled-outsiders/check_width_bands.py --workers 2
python3 research/straddled-outsiders/check_grouped_five.py --workers 2
python3 research/order-cover/replay.py --workers 4
python3 research/three-pair-order-extension/replay.py --workers 4
python3 research/exterior-two-singletons/replay.py --workers 4
python3 research/nested-three-pair-cells/replay.py --workers 4
python3 research/three-straddled-incoming/replay.py --workers 4
python3 research/negative-exterior-pairs/replay.py
python3 research/three-pair-shared-orders/replay.py --workers 4
python3 research/homogeneous-three-pair-cells/replay.py --workers 4
python3 research/three-pair-mixed-orders/replay.py --workers 4
python3 research/three-pair-sign-5-506/replay.py --workers 4
python3 research/three-pair-cell-eight/replay.py --workers 4
python3 research/two-pair-refinement/replay.py --workers 4
python3 research/singleton-replacement/replay.py --workers 4
python3 research/separated-pair-widths/replay.py --workers 4
python3 research/two-pair-frontier/check.py
python3 research/wide-doublet-cells/replay.py --workers 4
python3 research/one-doublet-cells/replay.py --workers 4
python3 research/additional-doublet-cells/replay.py --workers 4
python3 research/terminal-doublet-cells/replay.py --workers 4
python3 research/three-doublet-hemispheres/replay.py --workers 4
python3 research/three-doublet-transfer/replay.py --workers 4
python3 research/two-doublet-coverage/replay.py --workers 4
python3 research/shared-contacts/replay.py
python3 research/reflected-doublet-cells/replay.py --workers 4
python3 research/three-pair-cells-49-313/replay.py --workers 4
python3 research/three-pair-sign-88-897/replay.py --workers 4
python3 research/three-pair-sign-671-997/replay.py --workers 4
python3 research/three-pair-sign-1014/replay.py --workers 4
python3 research/three-pair-cells-85-536/replay.py --workers 4
python3 research/three-pair-sign-133-1006/replay.py --workers 4
python3 research/three-pair-cells-307/replay.py --workers 4
python3 research/three-pair-cells-13-476/replay.py --workers 4
python3 research/three-pair-sign-723-1021/replay.py --workers 4
python3 research/three-pair-cells-279-488/replay.py --workers 4
python3 research/three-pair-cells-670-1011/replay.py --workers 4
python3 research/three-pair-cells-99/replay.py --workers 4
python3 research/three-pair-sign-552-935/replay.py --workers 4
python3 research/three-pair-cells-176-289/replay.py --workers 4
python3 research/three-pair-cells-1013/replay.py --workers 4
python3 research/three-pair-cell-498/replay.py --workers 4
python3 research/three-pair-cells-572-725/replay.py --workers 4
python3 research/three-pair-cell-489/replay.py --workers 4
python3 research/three-pair-cell-612/replay.py --workers 4
python3 research/three-pair-cells-4-45/replay.py --workers 4
python3 research/three-pair-cells-253-576/replay.py --workers 4
python3 research/three-pair-sign-406-451/replay.py --workers 4
python3 research/three-pair-cells-401-1016/replay.py --workers 4
python3 research/three-pair-cells-721-934-970/replay.py --workers 4
python3 checkpoint/live_ledger.py
```

The replays use integer or rational arithmetic, outward interval bounds, and Z3 decisions over rational linear constraints. The CSV ledger distinguishes the snapshot exclusions from those checked by the listed sign-class replays. Snapshot exclusions have the trust basis documented in the checkpoint. [Roadmap](ROADMAP.md)

Run `lake build` to check the Lean normalization, polynomial clearance equivalence and exact examples. The mathematical replays supply the geometric certificate checks. [Normalized model](classification/geometry/normalized-model.md)
