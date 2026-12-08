# Three-pair cell 489

At octagonal clearance, sign class 489 excludes a family of three parallel pairs and three singletons. The order cover reconstructs 37,451 distinct projected orders over all assignments of the parallel pairs.

| Exclusion | Distinct orders |
| --- | ---: |
| Restrictions from the original order cover | 9,232 |
| Additional restriction witnesses | 27,975 |
| Two normalized pairs | 110 |
| Earlier geometric exclusions | 134 |

The restriction witnesses use 100 shape variants and 382 kernel references. The homogeneous restrictions give 150 determinant words. The midpoint inequalities exclude 80 words directly. Subdivision excludes the other 70 words in 75 admissible circular layouts with 139 nodes and 101 contradictory leaves. The [geometric verifier](../homogeneous-pair-cells/branch_replay.py) checks coverage of the layouts and each exact implication.

Run the following command from the repository root.

```sh
python3 research/three-pair-cell-489/replay.py --workers 4
```
