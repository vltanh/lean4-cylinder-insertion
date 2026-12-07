# Three-pair cells from determinant-order restrictions

These 40 sign classes exclude nine axes at octagonal clearance when three parallel pairs and three singleton axes are present.

10, 41, 69, 93, 97, 122, 169, 213, 222, 285, 365, 368, 385, 388, 404, 411, 413, 426, 437, 446, 520, 547, 562, 619, 634, 654, 673, 696, 706, 720, 744, 787, 824, 860, 861, 864, 878, 922, 977, 1001.

The [certificate index](certificates.json) and [restriction table](restrictions.json.gz) cover every residual direction order. Each restriction records the six-group determinant order, the mask of retained groups, an endpoint and width restriction, and the certificate for the resulting order. Relabeling the groups, reversing their directions, exchanging the endpoints of a pair, and reflecting the configuration give equivalent order certificates.

The replay enumerates every placement of the three pairs for each primary label, applies the homogeneous-eight and existing projection exclusions, and reconstructs all surviving determinant orders. It checks each remaining order either by the cyclic-doublet argument or by its recorded restriction. A restriction may use the width implied by the original signed common normals before discarding a group. The auxiliary clearance bounds and the generic rotation argument include equality at the octagonal clearance. [Projection and perturbation](../../classification/geometry/three_pairs/proof.md) · [Half-side identities](../half-side-cells/README.md) · [Four-direction restrictions](../four-direction-cells/README.md)

From the repository root, run

```sh
python3 research/order-cover/replay.py --workers 4
```
