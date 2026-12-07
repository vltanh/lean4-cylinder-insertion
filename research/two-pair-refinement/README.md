# Two parallel pairs in sign classes 184, 769 and 953

For nine tangent axes of clearance at least $2\sin(\pi/8)$, sign classes 184, 769 and 953 exclude the partition $2+2+1+1+1+1+1$. The [projection tests](../two-doublet-coverage/projection-proof.md) enumerate the seven-direction determinant words for every canonical placement of the parallel pairs.

| Sign class | Grouped shapes | Projected frames | After archived restrictions | After width inference | Distinct terminal frames up to symmetry |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 184 | 147 | 11,349 | 45 | 44 | 44 |
| 769 | 83 | 37,167 | 43 | 39 | 25 |
| 953 | 47 | 75,639 | 122 | 35 | 35 |

The seven directions can be made generic while preserving the signed inequalities at the rational clearance used by the angular checkers. Reversing all seven directions preserves every crossing sign and complements the 35 triple determinants. The verifier retains the representative with first bit zero.

For a parallel pair whose feet subtend an angle below $152^\circ$, both feet lie in each relevant signed cap, each of half-width below $104^\circ$. The minor arc lies in every such cap. Since the feet are at least $45^\circ$ apart, the cap centers lie within $104^\circ-45^\circ/2<90^\circ$ of the arc midpoint. Required signed normal rays outside every open semicircle therefore force width at least $152^\circ$. The verifier applies the stronger width to the indicated frames. [Width inference and normalization](../foot-triangle-cells/cap_catalogue.md)

Of the 104 terminal frames, 85 contradict the strict spherical triangle half-excess, facing-angle and parallel-foot width constraints. The other 19 retain all nine feet and use spherical side comparisons together with one or more previously verified bounds. The closest-foot test uses a foot dot product above $0.54$ and bounds the corresponding skew direction tilt. The triangle test requires a pair of feet of dot product below $51/200$ in each triple. The centering test bounds the projections of the antipodal pair obtained by centering a wide doublet. Two frames also use hemisphere constraints on the shared directions. All tests retain equality at the original clearance. [Half-side inequalities](../half-side-cells/README.md) · [Closest-foot bound](../foot-distance-kernel/README.md) · [Foot triangles](../foot-triples/README.md) · [Centered pairs](../reflected-doublet-cells/README.md)

The replay checks 333 inherited restrictions and 104 terminal systems, regenerates the primary sign masks and pair placements, and checks that every projected frame has a certified restriction. Run from the repository root with a C++17 compiler and libz3 available.

```sh
python3 research/two-pair-refinement/replay.py --workers 4
```
