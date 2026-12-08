# Three-pair cell 498

At octagonal clearance, sign class 498 excludes a family of three parallel pairs and three singletons. The order cover reconstructs 19,374 distinct projected orders over all assignments of the parallel pairs.

| Exclusion | Distinct orders |
| --- | ---: |
| Restrictions from the original order cover | 781 |
| Additional restriction witnesses | 18,387 |
| Two normalized pairs | 138 |
| Earlier geometric exclusions | 68 |

The restriction witnesses use 90 shape variants and 300 kernel references. The homogeneous restrictions give 74 determinant words. The midpoint inequalities exclude 36 words directly. Subdivision excludes the other 38 words in 41 admissible circular layouts with 105 nodes and 67 contradictory leaves. The [geometric verifier](../homogeneous-pair-cells/branch_replay.py) checks coverage of the layouts and each exact implication.

Run the following command from the repository root.

```sh
python3 research/three-pair-cell-498/replay.py --workers 4
```
