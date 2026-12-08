# Surviving two-doublet frames

The table records one projected frame for each of 945 two-doublet sign classes, across 769 grouped layouts. Each row gives the primary label, the grouped shape before width inference, and its 35 determinant signs in the bit order used by `two_pairs/generate7.cpp`. These witnesses identify where the registered certificates leave a geometric question open. A packing would also have to realize the listed direction signs with tangent axes satisfying all 36 distance inequalities.

Run `python3 research/two-pair-frontier/check.py` from the repository root. The checker first compares the table with the live ledger, then reconstructs the primary chiralities and admissible two-doublet groupings. For each listed row, it verifies the following.

- Its shape occurs for the given primary label, and its determinant word or simultaneous reversal occurs among the 1,743,360 generated seven-direction words.
- Each four-direction circuit and its two possible sign extensions to each fifth direction avoid the Farkas, angular and weakened entries of the two-doublet projection archive.
- The straddler count, inferred widths, wide-pivot exterior capacities and separated-pair width bound allow the frame.
- No restriction to four through seven directions matches an archived determinant key from two-doublet coverage, half-side cells, order cover, two-pair refinement, separated-pair widths or singleton replacement. The comparison permits relabeling, reduced width floors and retaining either foot of a pair.
- The seven-direction frame also avoids the registered nested, normalized and mutually exterior coordinate families under the same relabelings and reduced width floors. The test permits all exterior-sign counts and all signs on the free determinant bits, enlarging the families under comparison.

The audit checks catalogue membership and matching. The individual certificate replays verify their underlying geometric exclusions. A new inequality, coordinate cover, or certificate for a previously untreated determinant word can resolve a listed frame.
