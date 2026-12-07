# Two parallel pairs in sign class 953

For nine tangent axes of clearance at least $2\sin(\pi/8)$, sign class 953 excludes the partition $2+2+1+1+1+1+1$. Its 47 canonical grouped shapes leave 75,639 distinct shape and determinant-word pairs after the [projection tests](../two-doublet-coverage/projection-proof.md).

Each of the seven group directions can be made generic while preserving the signed inequalities at the rational clearance used by the angular checkers. Reversing all seven directions fixes every crossing sign and complements every triple determinant. The verifier uses that symmetry to retain the representative with first bit zero.

The archived restrictions cover 75,517 frames before any additional width inference. For the remaining 122 frames, apply the signed-ray argument only to the indicated doublets. For a pair of width below $152^\circ$, both feet lie in each of the relevant signed caps, each of half-width below $104^\circ$. Its minor arc lies in every such cap. Since the feet are at least $45^\circ$ apart, the cap centers lie within $104^\circ-45^\circ/2<90^\circ$ of the arc midpoint. Required signed normal rays outside every open semicircle therefore force width at least $152^\circ$. Reapplying the restrictions covers 87 further frames. Each of the final 35 seven-direction systems is inconsistent by the strict spherical triangle half-excess inequalities, the facing-angle bounds and the parallel-foot width normalization. The certificate uses the same angular model for every terminal system. These tests retain equality at the original clearance. [Width argument](../foot-triangle-cells/cap_catalogue.md) · [Angular and half-side inequalities](../half-side-cells/README.md)

The replay checks 197 cited restrictions and all 35 terminal systems, regenerates the primary sign masks and all possible pair placements, and checks that each projected frame has a certified restriction. Run from the repository root with a C++17 compiler and libz3 available.

```sh
python3 research/two-pair-refinement/replay.py --workers 4
```
