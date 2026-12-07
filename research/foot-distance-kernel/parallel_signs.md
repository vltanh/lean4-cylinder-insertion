# A sign test for narrow parallel pairs

Take any of the remaining multiplicity rows, in which a parallel direction occurs at most twice. Suppose a doublet at clearance $d=\sqrt{2-\sqrt2}$ has feet $p,q$ with $\|p-q\|<2d$. Coorient its lines by $u$. For any outsider with foot $r$ and direction $v$, let $n=(u\times v)/\|u\times v\|$. The two signed distances $(p-r)\cdot n$ and $(q-r)\cdot n$ have absolute values at least $d$. Opposite signs would give $|(p-q)\cdot n|\ge2d$. Consequently these two rows of the sign graph agree at every outsider. This argument uses a strict width cutoff and retains equality in the original clearance.

The [ledger convention](../../checkpoint/closure.md) gives the same negative internal sign to all cooriented doublets. Switching the odd-degree vertices produces the unique Eulerian representative of a labeled switching class. Before that switch the vertices of each narrow doublet have equal degrees, since their outside rows agree. They are switched together or both left alone. Their internal sign persists and their outside rows still agree. A permutation preserves both properties, and a global complement changes every internal sign together.

Thus $k$ narrow doublets require $k$ disjoint pairs of twin vertices, all with the same internal sign, in the Eulerian sign graph. Here twins have identical neighbors outside their own pair. Compute a maximum matching among eligible pairs separately for each of the two internal signs and take the larger result. The table counts the 1,024 sign labels up to reflection.

| Maximum matching size | 0 | 1 | 2 | 3 | 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Sign labels | 354 | 412 | 195 | 52 | 11 |

In the full 1,024-label enumeration only 63 labels permit three narrow doublets, and only 258 permit two. At least two doublets therefore have chord at least $2d$ on 766 labels in the three-doublet row. A closest-foot pair at the target has chord less than one. On any of the 354 labels without twins, that pair necessarily has distinct directions. The other 670 labels can still admit a closest skew pair. These are reductions within the sign cells.

Run **python3 parallel_signs.py** to regenerate the 1,024 representatives and the matching counts. Add **--csv** for one row per label. Use **--open** to intersect these bounds with the current three-doublet ledger.
