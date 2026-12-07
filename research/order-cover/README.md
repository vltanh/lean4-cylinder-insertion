# Three-pair cells from determinant-order restrictions

These 208 sign classes exclude nine axes at octagonal clearance when three parallel pairs and three singleton axes are present.

10, 12, 18, 22, 28, 31, 32, 33, 37, 41, 43, 53, 54, 59, 60, 62, 67, 69, 71, 72, 75, 79, 82, 83, 86, 89, 92, 93, 97, 101, 106, 112, 122, 129, 137, 164, 168, 169, 190, 192, 196, 204, 213, 222, 229, 237, 264, 285, 288, 295, 297, 306, 312, 315, 319, 322, 328, 329, 331, 332, 339, 341, 343, 346, 355, 357, 359, 360, 365, 368, 369, 370, 373, 374, 375, 385, 388, 395, 400, 403, 404, 410, 411, 413, 421, 426, 427, 429, 433, 437, 439, 444, 446, 459, 461, 463, 464, 466, 474, 503, 505, 508, 514, 520, 521, 522, 526, 535, 540, 541, 543, 546, 547, 549, 554, 559, 562, 568, 575, 578, 590, 591, 593, 596, 614, 618, 619, 620, 626, 627, 628, 634, 637, 642, 643, 645, 646, 647, 654, 663, 664, 666, 668, 672, 673, 680, 683, 684, 687, 688, 691, 694, 696, 704, 705, 706, 714, 720, 730, 735, 741, 744, 750, 755, 756, 758, 761, 774, 786, 787, 793, 799, 805, 811, 817, 818, 824, 836, 841, 845, 846, 859, 860, 861, 864, 869, 872, 878, 888, 890, 907, 908, 910, 915, 919, 922, 924, 926, 929, 955, 968, 975, 977, 986, 992, 1001, 1010, 1015.

The [certificate index](certificates.json) and [restriction table](restrictions.json.gz) cover every residual direction order. Each restriction records the six-group determinant order, the mask of retained groups, an endpoint and width restriction, and the certificate for the resulting order. Relabeling the groups, reversing their directions, exchanging the endpoints of a pair, and reflecting the configuration give equivalent order certificates.

The replay enumerates every placement of the three pairs for each primary label, applies the homogeneous-eight and existing projection exclusions, and reconstructs all surviving determinant orders. It checks each remaining order either by the cyclic-doublet argument or by its recorded restriction. A restriction may use the width implied by the original signed common normals before discarding a group. The auxiliary clearance bounds and the generic rotation argument include equality at the octagonal clearance. [Projection and perturbation](../../classification/geometry/three_pairs/proof.md) · [Half-side identities](../half-side-cells/README.md) · [Four-direction restrictions](../four-direction-cells/README.md)

The replay reconstructs 193,765 distinct projected words, including 191,216 with explicit restrictions and 33 excluded by the [wide-pair packing bound](../straddled-outsiders/outside.md). The [five-straddled-outsider theorem](../straddled-outsiders/grouped_five.md) excludes 4 further words. Every other word has a cyclic straddle. Some restrictions combine the [sign-specific exterior capacities](../straddled-outsiders/outside_occupancy.md), [foot caps](../induced-cells/pivot_foot_caps.md) and [outsider angle ratios](../straddled-outsiders/outsider_ratios.md) with the existing bearing-span, width, shared-side or closest-foot constraints. All conditions within a restriction apply to the same set of transverse feet and directions.

From the repository root, run

```sh
python3 research/order-cover/replay.py --workers 4
```
