# Three-pair cells from determinant-order restrictions

These 114 sign classes exclude nine axes at octagonal clearance when three parallel pairs and three singleton axes are present.

10, 18, 28, 32, 33, 41, 53, 54, 59, 60, 69, 71, 72, 79, 82, 86, 93, 97, 101, 106, 122, 129, 164, 168, 169, 190, 192, 213, 222, 285, 288, 295, 297, 306, 328, 329, 331, 341, 360, 365, 368, 373, 385, 388, 400, 404, 410, 411, 413, 426, 437, 439, 446, 459, 503, 508, 514, 520, 521, 541, 546, 547, 554, 559, 562, 575, 596, 614, 618, 619, 620, 626, 627, 634, 645, 646, 654, 666, 672, 673, 684, 696, 704, 706, 720, 735, 744, 750, 755, 761, 786, 787, 805, 811, 817, 818, 824, 836, 859, 860, 861, 864, 878, 888, 890, 907, 908, 910, 922, 926, 929, 977, 1001, 1015.

The [certificate index](certificates.json) and [restriction table](restrictions.json.gz) cover every residual direction order. Each restriction records the six-group determinant order, the mask of retained groups, an endpoint and width restriction, and the certificate for the resulting order. Relabeling the groups, reversing their directions, exchanging the endpoints of a pair, and reflecting the configuration give equivalent order certificates.

The replay enumerates every placement of the three pairs for each primary label, applies the homogeneous-eight and existing projection exclusions, and reconstructs all surviving determinant orders. It checks each remaining order either by the cyclic-doublet argument or by its recorded restriction. A restriction may use the width implied by the original signed common normals before discarding a group. The auxiliary clearance bounds and the generic rotation argument include equality at the octagonal clearance. [Projection and perturbation](../../classification/geometry/three_pairs/proof.md) · [Half-side identities](../half-side-cells/README.md) · [Four-direction restrictions](../four-direction-cells/README.md)

From the repository root, run

```sh
python3 research/order-cover/replay.py --workers 4
```
