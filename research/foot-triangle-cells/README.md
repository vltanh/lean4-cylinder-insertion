# Foot-triangle exclusions with three parallel pairs

A second archive proves additional complete primary classes using cyclic straddling, four-direction geometry and equatorial deletion. [Four-face and equatorial catalogue](cap_catalogue.md)

At the octagonal clearance, the original catalogue labels **38, 142, 277, 456, 457, 468, 487, 532, 545, 569, 597, 686, 711, 812, 833, 876 and 884** are impossible in the partition $2+2+2+1+1+1$. This includes every grouping and compatible direction order for each label, with equality permitted at the target. These exclusions use the [diameter bound for three tangency feet](../foot-triples/README.md).

These seventeen exclusions reduce the live ledger from 3,822 open cells to 3,805. The certificate uses 192 rational angular checks, 1,947 distinct restrictions, and 68 distinct terminal direction words.

The checker re-enumerates the 1,024 primary labels, their admissible groupings for the selected labels, and all 11,904 candidate direction determinant words. It filters these using the [four- and five-direction projection certificates](../three-doublet-transfer/README.md). On the survivors it independently checks each restriction to a smaller set of groups, every relabeling and each rational angular infeasibility record. Finally it proves the remaining direction words impossible using the three-foot inequality. For the last two direction words of label 487, the common interval available to a parallel pair supplies an extra geometric constraint. [Equatorial interval proof](equatorial_caps.md)

From the repository root, replay the triple bound and the sign-cell deductions with these commands. The [existing projection replay](../three-doublet-transfer/replay.py) checks the inherited projection certificates.

```sh
python3 research/foot-triples/check_constants.py
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all research/foot-triples/check_triangle.cpp -o /tmp/cylinder-foot-triangle
/tmp/cylinder-foot-triangle
python3 research/foot-triangle-cells/replay.py --workers 4
python3 checkpoint/live_ledger.py
```

## Using a long foot edge in every triangle

Suppose a packing has separation at least $7653/10000$. The foot-diameter theorem gives a pair with foot dot product below $0.255$ in every triple. The replay uses $c=0.255$, $0.256$ or $0.276$. Each cutoff permits every actual triangle to designate a pair of dot product strictly below $c$.

For a pair of distinct directions put $h,k$ for the signed angular heights of their respective feet above the equator perpendicular to the shared normal, and let $\lambda$ be the angle between the projections of the feet into that equator. These projections lie along the corresponding transverse directions. If their signs agree, $\lambda$ equals the oriented direction side angle. Otherwise it is the supplementary angle. The ray signs are determined by the same closed transverse stars used in the closest-pair proof. At a pole the longitude is immaterial to the formula.

Writing $F$ for the spherical foot distance, direct expansion of $\cos F=\sin h\sin k+\cos h\cos k\cos\lambda$ gives
$$
\sin^2(F/2)=
 \sin^2((h-k)/2)\cos^2(\lambda/2)+
 \cos^2((h+k)/2)\sin^2(\lambda/2).
$$
If $|h-k|\le u$ and $\lambda\le b$, the right side is at most $x+(1-x)\sin^2(b/2)$, where $x=\sin^2(u/2)$. The checker replaces each sine square by an upper rational enclosure and uses monotonicity in both squares on the unit interval. When the resulting bound is less than $(1-c)/2$, this pair cannot have dot product below $c$.

For each pair the formula allows a Boolean flag only if the pair can be long according to those bounds. Each three-foot subset must have a flagged pair. For records with an internal-pair test, an internal pair may supply the long edge only when the minor angle of its two azimuths exceeds 73 degrees. Other records allow any internal pair to supply it. For a word of an actual packing one satisfying flag assignment marks all actual long pairs and permits the internal pairs, so an unsatisfiable relaxation excludes that word.

For the short-graph records, mark actual long edges and take the complement on cross-group edges. Include an internal doublet edge when its angular gap is at most 75 degrees. These marked short edges form a subgraph of the certified short graph at cutoff $51/200$, so their degrees are at most four, each pair has at most two common neighbors, and there are at most 13 edges. The optional strict-angle constraints come from the existing hemisphere certificate.

The additional conditions in each record are the split bounds, spherical side order and either the shared hemisphere distribution or the joint closest-pair test. Generic perturbation of whole groups stays above $7653/10000$ from an initial octagonal packing and preserves the within-doublet widths. Z3 uses rational linear real arithmetic with finite disjunctions. The grouped-word check is one part of the complete primary-label census.
