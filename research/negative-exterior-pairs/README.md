# A six-exterior-axis obstruction and cell 1007

The primary sign class 1007 at parallel multiplicities $2+2+2+1+1+1$ cannot attain octagonal clearance. The following exclusion supplies its last ten direction orders. Of 2,627 distinct projected orders, the original order cover supplies 185 restriction witnesses, the archive here supplies another 2,377, and previous geometric theorems exclude 55. [Certificate index](certificates.json) · [Restriction witnesses](restrictions.json.gz) · [Previous exterior exclusions](../exterior-two-singletons/README.md)

Let $P$ straddle exactly one singleton $S$. Suppose its six exterior feet have the same sign. They consist of a homogeneous pair $A$ straddling nobody, a second pair $Q$ straddling the other two singletons $T,U$, and the two feet of $T,U$. Neither $P$ nor $Q$ straddles another pair. All six exterior feet are negative. Indeed, if the pivot half-width $h$ were at least 76 degrees, neither sign could hold six feet. Below this width a positive foot is impossible at a pivot with a straddled axis. Straddling $S$ forces $h>49$ degrees. [Exterior sign and width bounds](../straddled-outsiders/exterior_signs.md) · [Exterior capacity](../straddled-outsiders/exterior_capacity.md)

Normalize $A$ to width 45 degrees in the original configuration. The width of $Q$ exceeds 99 degrees because the two projections of its feet must enclose a singleton with a clearance of $d=7653/10000$ on each side. Remove $S$. Orient each exterior normal toward the pivot midpoint. Let $\alpha$ denote its bearing from that midpoint direction, and let $\psi$ denote the phase deviation of the negative exterior foot. The necessary inequality is
$$
\cos\psi+\cos(h+|\alpha|)\ge d.
$$
For every admissible negative foot, replacing $h$ by 49 degrees relaxes this inequality. Thus a single chart suffices for the exterior feet over all possible pivot widths. In that chart the negative phases lie in an interval of length below 180 degrees because $d>\cos(49^\circ)$. Naming the $Q$ endpoints in increasing phase order measures their minor width by their phase difference. [Normalization](../straddled-outsiders/outside.md) · [Negative exterior chart](../straddled-outsiders/paired_orders.md)

All four $A,Q$ crossings have a common sign. Each of $T,U$ has a common crossing sign to both $A$ endpoints and opposite crossing signs to the two $Q$ endpoints. The two singletons also clear one another. The checker enumerates each placement of the two parallel pairs, retains both phases of $Q$ and locks the two $A$ phases 45 degrees apart. It adds the two interchangeable negative singleton feet in index order, allowing repeated coarse boxes, and jointly subdivides the remaining placements until every tuple fails an exact interval test. The computation uses the full range of $Q$ widths above 99 degrees. [Interval verifier](../three-straddled-incoming/check.cpp)

Run from the repository root with assertions enabled.

```sh
python3 research/negative-exterior-pairs/replay.py
```
