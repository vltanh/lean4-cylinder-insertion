# The nine-axis rook-graph chirality is impossible at insertion clearance

Orient nine pairwise nonparallel lines with unit directions $u_i$ and perpendicular unit feet $p_i$. Use the sign of $(p_i-p_j)\cdot(u_i\times u_j)$ for each pair. No configuration at the eight-ring clearance has sign class 46 after line reversals, relabeling and reflection.

The Eulerian representative of class 46 is the $3\times3$ rook graph. Put the nine labels on the following squares. The marked edges are precisely the pairs in the same row or column.

| | | |
|---|---|---|
| 0 | 8 | 3 |
| 7 | 1 | 4 |
| 5 | 2 | 6 |

Deleting any one of the nine labels leaves the same eight-axis sign class, 1304228. That class has a strict clearance witness. The witness and deletion table are in `classification/eight_extensions/README.md` in the [source bundle](../../../IMPORT_STATUS.md).

## Exhaustive determinant test

The nine directions give 84 signed triple determinants. At clearance at least $d=2\sin(\pi/8)>153/200$, all pair signs persist under sufficiently small independent rotations, and all axis distances stay strictly above $153/200$. Thus we can choose all determinants nonzero, also when the original drawing had coplanar direction triples or distances exactly $d$. The Grassmann–Plücker sign identities on all relevant five-subsets are necessary for the determinant word. Reversing every direction preserves the pair signs and reverses every triple sign. Normalize the word by fixing its first bit.

The projection tests on four and five directions supply integer Farkas contradictions. The angular tests supply 66 exact rational-linear unsatisfiability decisions, including 55 on six directions. Every restricted model is mapped back to its original directions, orientations, and determinant signs. The verifier produces 8,100 smaller-support clauses and 62,496 six-direction clauses. Each forbids a locally impossible restriction within the full determinant word.

Independent permutations of the rows and columns, and transposition, give 72 grid symmetries. The map $(r,c)\mapsto(r+c,r-c)$ modulo three interchanges marked and unmarked edges. Composing it with the ordinary grid symmetries gives 72 more maps, allowed by spatial reflection. Reflection changes the signs of all triple determinants, which disappears when the word is normalized against its first bit. For each of the 144 maps the checker verifies the action on the edge signs and the triple signs. It requires the first 14 free bits of the chosen word to be lexicographically no greater than the corresponding prefix of every transformed word. An orbit representative always satisfies these conditions.

There are 630 common-index Grassmann–Plücker constraints. A second reconstruction checks each of the 1,152 local relabelings on the 84 six-direction subsets. The final finite Boolean system is unsatisfiable. Hence no realization can attain the target clearance. The same conclusion applies to a parallel-limit label whenever one of the admissible twists in `classification/homogeneous/proof.md` has this sign class. A twist sequence tends to the original distances, so its sufficiently late terms also exceed the auxiliary threshold.

Run `python3 rook_graph.py` for the independent grid and group-action check. Run `python3 replay.py --workers 2` to rederive all required local contradictions, rebuild the signed clauses and obtain the final Boolean verdict. Adding `--without-symmetry` omits every symmetry-breaking inequality. The Boolean system also returned unsatisfiable in this form. The optional `--smt output.smt2` writes the exact final solver input.

The independent-twist join over all groupings removes two further grouped one-pair possibilities, leaving the counts of whole principal cells unchanged. Run `python3 propagate.py` for that join.

## A surviving sign class

Sign class 874 illustrates the current obstruction to extending this proof. It admits a word of 84 determinant signs for which every six-direction subset passes the angular test, including the subsets outside the 55 exclusions above. The 84 subsets give 37 distinct rational-linear systems. Each is satisfiable. The result concerns necessary conditions and leaves the nine-line realization question open. Run `python3 check_other_words.py` to verify this word and the eight recorded catalogue survivors in `other_words.csv` in the bundle’s `classification/geometry/skew46/` directory.

Two seven-direction subsystems exclude that particular word. A different word for the same sign class passes every seven- and eight-direction test and the full coarse nine-direction angular relaxation with strict margin. Fourteen actual sine-projection comparisons in the angular assignment fall below the target. The rational witness and verifier are in the bundle’s `classification/geometry/skew46/seven874/` directory.
