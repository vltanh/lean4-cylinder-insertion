# Two parallel pairs and five singleton directions

At the target separation, sign class 46 cannot occur with two pairs of parallel axes and five further axis directions. The projected-sign enumeration gives 179,190 group assignments for this multiplicity row, including 203 assignments of class 46. They reduce to 69,230 group-sign patterns after allowing direction reversal, permutation of like groups, reversal of the labels of a split doublet, and global reversal. The remaining 1,023 original sign classes are undecided by this calculation.

As in the adjacent doublet proofs, perturb the seven distinct group directions generically while retaining all cross-group distances above 153/200. The upper bounds on the dot products within doublets use their original widths, which are invariant when each group is rotated rigidly. Let the sign of each of the 35 increasing triple determinants be a binary variable. Global negation preserves all circuit sign tests, so one of the determinant signs is fixed. Generate their assignments recursively. For every common index and every four of the other indices, the three nonzero terms of the three-term Grassmann–Plücker relation have mixed signs. The program tests each such necessary constraint as soon as its last sign is assigned. Exactly 1,743,360 assignments survive. All physically realizable generic assignments are included.

For each four-set in increasing order, cofactor expansion gives its unique dependence signs up to overall negation. Its four direction groups must pass every corresponding projection constraint from the three-doublets proof. Each of the three other groups can be added with either coefficient sign while preserving the signs on the original four-set, since those directions span three-space. The program therefore also imposes the necessary five-group projection inequalities for both such signs. A single determinant assignment must pass all these tests over all 35 four-sets. All 53 linear contradictions used by the final replay are certified explicitly by positive integer multipliers. A subset model absent from the lookup table imposes no restriction.

Run from this directory. Python requires only the standard library.

```sh
g++ -O3 -std=c++17 forms.cpp -o forms
./forms < ../../chirality/mirror-classes.txt > forms.csv
g++ -O3 -std=c++17 sevenforms.cpp -o sevenforms
./sevenforms 2
g++ -O3 -std=c++17 generate7.cpp -o generate7
./generate7
python verify.py
g++ -O3 -std=c++17 decision7.cpp -o decision7
./decision7 verified_ids.txt
```

The status table two_pairs_final.csv records 0 for this partition's excluded sign class. The two determinant and grouped-form intermediate files can be regenerated with the commands above.

To regenerate all grouped decisions, compile and run decision7_all.cpp with verified_ids.txt, then compile and run map_grouped.cpp. The resulting grouped_decisions.csv gives the individual verdict for every raw group assignment.
