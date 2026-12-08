# Three-pair cells 406, 451

At octagonal clearance, sign classes 406, 451 exclude a family of three parallel pairs and three singletons. The order cover reconstructs 43,396 distinct projected orders over all assignments of the parallel pairs.

| Exclusion | Distinct orders |
| --- | ---: |
| Restrictions from the original order cover | 18,576 |
| Additional restriction witnesses | 24,142 |
| Two normalized pairs | 187 |
| Earlier geometric exclusions | 491 |

The restriction witnesses use 148 shape variants and 517 kernel references. The homogeneous restrictions give 167 determinant words. The midpoint inequalities exclude 100 words directly. Subdivision excludes the other 67 words in 71 admissible circular layouts with 873 nodes and 362 contradictory leaves. The [geometric verifier](../homogeneous-pair-cells/branch_replay.py) checks coverage of the layouts and each exact implication.

Run the following command from the repository root.

```sh
python3 research/three-pair-sign-406-451/replay.py --workers 4
```
