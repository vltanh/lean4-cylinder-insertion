# Contact-tree classification at the eight-ring clearance

At $d=\sqrt{2-\sqrt2}$, geometric feasibility of nine tangent axes reduces to **89 trees with direction multiplicities and 238 continuous parameter families**. The finite cover is independent of previously recorded sign-cell exclusions. With the repository's exclusions of all triples and the four-doublet row, **34 trees and 88 families** suffice. Each family has 13–16 angle parameters in those four rows. Five 16-parameter trees cover the all-skew row when coarser feasible multiplicities are included separately.

| Distinct directions | Parallel pairs in remaining rows | Trees | Parameter families | Parameters per family |
| ---: | ---: | ---: | ---: | ---: |
| 6 | 3 | 7 | 26 | 13 |
| 7 | 2 | 13 | 40 | 14 |
| 8 | 1 | 9 | 17 | 15 |
| 9 | 0 | 5 | 5 | 16 |

## Why these cover feasibility

Among feasible arrangements choose one with fewest distinct directions. A common direction for all nine would put their feet on a great circle with some gap at most $40^\circ$. With two directions, rotate one parallel class about their common normal until the directions agree. All cross-class normal-projection differences persist up to the limit and lower-bound the resulting parallel distances. This gives the same contradiction. For three or more classes the repository's cut-rotation lemma gives a representative whose graph of contacting **direction classes** is connected and bridgeless. Each edge denotes at least one pair of axes at distance exactly $d$. Repeatedly delete redundant edges to obtain an edge-minimal bridgeless spanning graph. The argument concerns existence of a representative. An arbitrary feasible placement need not have these contacts. [Contact reduction and complete ear census](../../classification/contact_graphs/contact_reduction.md)

Mark each vertex by the number of parallel axes in its class. The verifier checks direct multiplicity-preserving spanning-tree embeddings for every marking of every minimal graph. For the four remaining rows there are 558 such markings, or 253 up to automorphism. For all partitions with at least three classes there are 1,073 markings. The optimality checker proves that 88 is the least total cost among covers using these tree families for the given marked skeletons, with the parent-foot assignments counted below. If minimizing only the tree count, 31 trees suffice at a cost of 110 families. The selected trees need only be subgraphs. Other contacts, including additional contacts along a tree edge, are allowed.

## Two angles per tree edge

Fix one reference line at the root by a common rotation. To construct a child line touching parent $p+\mathbb R u$, choose a unit normal $n\perp u$ and a unit direction $v\perp n$. Put
$$
 t=p\cdot n+d,\qquad p'=t n+\sqrt{1-t^2}\,(v\times n).
$$
Keep $|t|\le1$ and $u\times v\ne0$ for distinct classes. Then $p'$ is a unit foot perpendicular to $v$, with signed separation $d$ on $n$. Conversely choose the actual common normal with positive signed difference of foot projections. The two orientations of the child direction recover both choices of transverse component, including the endpoint $|t|=1$. This constructs every tree contact using two circle parameters per edge. A chart here means one continuous parameter family with circle parameters; a further conversion to bounded rational coordinate boxes may introduce multiple patches.

A class of multiplicity $s$ takes $s-1$ additional circle parameters for its other feet. Label the incoming contact foot first in each nonroot class and use the first outgoing contact foot at the root. Each remaining incident tree contact has $s$ possible parent feet in that class. Thus the number of families for a tree is $\prod_i s_i^{\deg(i)-1}$, and their number of continuous parameters is $2(m-1)+(9-m)=m+7$ for $m$ classes. Keep tangency, distinctness of the class directions, the within-class chord inequalities and **all 36 distances**. For a closed-domain interval search a boundary coalescence is permissible as a relaxation when the original division-free distance tests are retained. Cover every such boundary in any feasibility conclusion.

Bridgelessness supplies cheap additional equations. For each tree edge remove it and take its fundamental cut. A different **group edge** must also cross that cut at contact. For two distinct groups a contact is equivalent to one of their exact skew-distance slacks vanishing. After requiring every original inequality, these alternatives can be encoded by a product being zero. One condition per tree edge suffices because every nontree edge already lies on a cycle with its tree path.

## Eliminating a final singleton bearing

If a leaf is a singleton, fix the preceding frames and its parent normal $n$, so $t$ and $s=\sqrt{1-t^2}$ are fixed. Its last variable is the oriented circle direction $v\perp n$. The leaf moment $p'\times v=t(n\times v)+sn$ is affine in $v$. For a fixed other axis with direction $w$, foot $q$ and moment $q\times w$, its skew inequality is
$$
 [v\cdot(q\times w)+w\cdot(t(n\times v)+sn)]^2\ge d^2[1-(w\cdot v)^2].
$$
The foot-chord inequality $2-2p'\cdot q\ge d^2$ is linear in $v$. The standard circle half-angle parameter turns these tests into polynomials of degree at most four after clearing positive denominators. Isolating their real roots, checking the intervals and roots themselves, and testing the omitted circle point gives an exact one-variable leaf decision for fixed preceding algebraic data. Identically zero polynomials and projective endpoints are allowed. Uniform elimination over ranges of the preceding parameters is a further task.

## Reproduce

Run from this directory with Python 3.10 or newer and assertions enabled. Compile the repository's ear enumerator to regenerate its skeleton catalog when auditing the input.

```sh
c++ -O2 -std=c++17 ../../classification/contact_graphs/ears.cpp -o /tmp/cylinder-contact-ears
/tmp/cylinder-contact-ears > /tmp/cylinder-contact-skeletons.csv
python3 verify_all.py /tmp/cylinder-contact-skeletons.csv
python3 verify.py /tmp/cylinder-contact-skeletons.csv
python3 optimality.py /tmp/cylinder-contact-skeletons.csv
python3 check_coordinates.py
python3 path_control.py
python3 cycle_control.py
```

The last control realizes nine skew axes with exactly nine prescribed cyclic contacts at $3/4$ and each of the 27 remaining distances strictly above $0.7686$. It checks the full parameterization and the additional contacts under a known feasible lower threshold. The combinatorial template cover is verified. Global infeasibility of its continuous families at $d$ remains open.
