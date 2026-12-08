# Three-pair cell 612

At octagonal clearance, sign class 612 excludes a family of three parallel pairs and three singletons. The order cover reconstructs 14,924 distinct projected orders over all assignments of the parallel pairs.

| Exclusion | Distinct orders |
| --- | ---: |
| Restrictions from the original order cover | 655 |
| Additional restriction witnesses | 14,181 |
| Two normalized pairs | 0 |
| Earlier geometric exclusions | 88 |

The restriction witnesses use 73 shape variants and 278 kernel references. The homogeneous restrictions give 76 determinant words. The midpoint inequalities exclude 44 words directly. Subdivision excludes the other 32 words in 34 admissible circular layouts with 34 nodes and 34 contradictory leaves. The [geometric verifier](../homogeneous-pair-cells/branch_replay.py) checks coverage of the layouts and each exact implication.

Run the following command from the repository root.

```sh
python3 research/three-pair-cell-612/replay.py --workers 4
```
