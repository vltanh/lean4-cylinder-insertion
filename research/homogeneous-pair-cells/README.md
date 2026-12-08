# Three homogeneous parallel pairs

Consider nine tangent axes in six direction groups, three doublets and three singletons. Every common normal separates its two groups with a single sign. At octagonal clearance, every doublet can be narrowed to exactly 45° while keeping these signs and clearances. The [wide-pair exclusion](../straddled-outsiders/outside.md) puts each width below 152°, where [minor-arc normalization](../foot-triangle-cells/cap_catalogue.md) applies. Perform this normalization before the [generic direction perturbation](../../classification/geometry/three_pairs/proof.md). The rational tests below use the remaining clearance of 0.7653.

## Signed rays at a midpoint

Let the two widths on an edge be $w_i,w_j\in\{0,45^\circ\}$. A singleton is its own midpoint. In each perpendicular foot circle, orient the outgoing common normal toward that group's feet using the edge sign. Write $e_i,e_j$ for the unsigned angular errors of the midpoint relative to the respective signed rays. The signed height of every endpoint toward its ray is at least $d-1$, where $d=0.7653$. Thus each endpoint is less than 104° from that ray. For a 45° doublet, the intersecting ray constraints on its endpoints place the ray within $104^\circ-22.5^\circ$ of the minor-arc midpoint. The least signed height in each group is therefore $\cos(e_i+w_i/2)$. Taking the pair of endpoints attaining those minima gives

$$\cos(e_i+w_i/2)+\cos(e_j+w_j/2)\ge d.$$

The [midpoint verifier](midpoint_replay.py) encloses the allowed region by closed rectangles of side one eighth of a degree. Cosine decreases on the entire tested range. Outward rational cosine values at the lower corner of each rectangle suffice to test whether it can intersect the region. The maxima of thirteen nonnegative linear forms at the retained upper corners give rational pair bounds.

In each tangent circle the determinant word supplies the cyclic order of the folded rays and their signs. The variables $z$ measure their angles in the first semicircle. Unfold the signed rays at a chosen gap and require a common midpoint within the respective angular errors. At a doublet, all rays are within 81.5° of the midpoint, so a gap must contain at least a semicircle. At a singleton all five gaps are tested. For the actual errors $e,f$ and ray angle $a$, the three circle distances obey $|e-f|\le a\le e+f$ and $e+f+a\le360^\circ$. The spherical triangle angles for the oriented directions satisfy the strict excess and supplement inequalities used in the [shared-side verifier](../half-side-cells/README.md).

## Convex bounds for shared sides

For a spherical direction triangle with angles $A,B,C$, set $X_0=(A+B+C-180^\circ)/2$, and $X_1=A-X_0$, $X_2=B-X_0$, $X_3=C-X_0$. The four arguments lie in $(0,180^\circ)$. Set $Y_j=-\ln\sin X_j$ with sine taken in degrees. When $c$ is the spherical side opposite $C$, the half-side identity gives

$$-\ln\tan^2(c/2)=Y_0+Y_3-Y_1-Y_2.$$

One variable represents the left side for every triangle containing that edge. The function $f(x)=-\ln\sin(\pi x/180)$ is convex. Its tangents provide global lower bounds. On a verified closed interval inside its domain the secant through upper endpoint enclosures provides an upper bound. The [logarithm verifier](log_half_side.py) uses rational sine enclosures, range reduction by powers of two, and the positive series $\ln t=2\sum_{j\ge0}q^{2j+1}/(2j+1)$ for $q=(t-1)/(t+1)\in[0,1/3]$. A geometric tail bounds the remainder. Rational enclosures of the derivative and the 180° domain diameter account for all rounding in the global tangents.

The [branch verifier](branch_replay.py) also uses the [lower bounds on hemispherical hull area](../direction-area/parallel_hull.md) that follow from the three normalized pairs. A determinant word can admit several singleton circular layouts. The checker conjoins the negations of all archived layouts with the unrestricted midpoint constraints. A contradiction proves that their union covers every placement. For each archived layout it then checks every claimed half-side interval before inserting its secant bounds. A split at a rational angle retains both closed subintervals. Every terminal node must give a contradiction, and the checker verifies that the root is fully covered. The archive supplies supporting-row indices for each bound or contradiction. The [linear verifier](linear_dual.py) checks the nonnegative rational linear combination directly. Z3 can also replay an implication from the same selected rows.

The [word index](words.json) identifies the method for each determinant word. Entries apply to the full nine axes in the indicated six groups. Run the complete replay or select one word with `--word`.

```sh
python3 research/homogeneous-pair-cells/replay.py --workers 4
```
