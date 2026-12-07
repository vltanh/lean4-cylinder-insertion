# Three-pair exclusions from shared spherical side lengths

These 102 complete sign classes in the partition $2+2+2+1+1+1$ are excluded at octagonal clearance, including equality.

1, 2, 7, 14, 29, 51, 58, 76, 77, 104, 109, 127, 140, 159, 162, 173, 182, 183, 186, 193, 198, 206, 208, 211, 228, 231, 235, 242, 251, 261, 290, 293, 305, 310, 321, 330, 334, 335, 337, 363, 366, 376, 398, 409, 417, 424, 432, 458, 478, 483, 485, 502, 504, 507, 516, 531, 557, 577, 583, 584, 585, 592, 595, 605, 621, 633, 641, 655, 661, 665, 685, 690, 693, 718, 724, 734, 754, 760, 780, 783, 790, 796, 804, 819, 838, 870, 887, 892, 902, 936, 937, 943, 945, 959, 967, 993, 998, 1000, 1002, 1003, 1005, 1008.

For a generic triple of oriented unit directions take the spherical triangle with interior angles $A,B,C$ and put $E=(A+B+C-\pi)/2$. Each of $E,A-E,B-E,C-E$ lies strictly between zero and $\pi$. The spherical cosine rule gives the half-side identity

$$\tan^2(c/2)=\frac{\sin E\,\sin(C-E)}{\sin(A-E)\,\sin(B-E)}.$$

The same side $c$ occurs in every triangle on that pair of directions. One shared real variable for $-16\log_2(\tan^2(c/2))$ therefore has a linear expression in each triangle's four log-sines. Known circular orders of the common normals give the angles. Outward rational bounds on the log-sines at fixed angles turn the conditions into exact linear arithmetic. Some contradictions need only strict positivity of the four half-excesses. Others use determinant magnitude identities, [four-group moment cancellation](moment_circuit.md), or [the cap occupancy bound on direction diameters](direction_diameter.md). [Half-side identity](../direction-area/half_side.md) · [Angular bounds](../additional-doublet-cells/README.md) · [Width normalization and generic limits](../foot-triangle-cells/cap_catalogue.md)

The [certificate index](certificates.json) and its [compressed restriction table](restrictions.json.gz) use 1337 geometric restrictions. The verifier reconstructs the primary masks, pair assignments and compatible determinant orders. It replays each cited exclusion, checks every restriction and relabeling, and compares the resulting cover with the reconstructed catalogue. The argument permits equality at the original clearance: the inherited [perturbation argument](../../classification/geometry/three_pairs/proof.md) supplies a generic direction order with the slack needed by the angular bounds. Repeated source certificates use the same archive entries as their original verifiers.

From the repository root run

```sh
python3 research/half-side-cells/replay.py --workers 4
python3 checkpoint/live_ledger.py
```
