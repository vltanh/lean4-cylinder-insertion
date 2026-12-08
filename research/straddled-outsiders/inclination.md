# Direction inclinations of straddled outsiders

Among three straddled outsiders on the same meridional branch, at least one has direction making an unoriented angle below $46^\circ$ with the pivot direction. For two such outsiders the bound is $77^\circ$. A pivot straddling at least five outsiders has a straddled direction within $46^\circ$. A pivot straddling six has at least one such outsider on each branch. All bounds hold at clearance $d_0=7653/10000$.

Let $\beta_i,\beta_j$ be the inclinations of the outward-oriented directions to the oriented pivot and let $A=|\alpha_i-\alpha_j|<82^\circ$. The signed angle between the two meridional frames after parallel transport has magnitude $|180^\circ-B-C|$, where $B,C$ are the other angles in the spherical triangle of these directions and the pivot. To see this, transport around the triangle. Its spherical excess is $A+B+C-180^\circ$, and the meridian bearings at the pivot differ by $A$ in the same orientation. Degenerate triangles follow by continuity. Napier's analogy gives
\[
\tan\left(\frac{180^\circ-B-C}{2}\right)
=\frac{\cos((\beta_i+\beta_j)/2)}{\cos((\beta_i-\beta_j)/2)}\tan(A/2)
=\frac{1-t_i t_j}{1+t_i t_j}\tan(A/2),
\qquad t_i=\tan(\beta_i/2).
\]
If both unoriented inclinations are at least $b$, the absolute value of the fraction is at most $\cos b$. For $0<k\le1$, the function $\tan(kx)/\tan x$ is decreasing for $0<x<90^\circ$. Its logarithmic derivative has the sign of $k\sin(2x)-\sin(2kx)\le0$ by concavity of sine. Thus a rational $k$ with $\tan(41^\circ k)\ge\cos b\tan(41^\circ)$ bounds the absolute transport angle by $kA$ throughout the bearing range.

The two-foot argument in the [capacity proof](README.md) now requires $k|\alpha_i-\alpha_j|+|\phi_i-\phi_j|>44.98^\circ$ on the same branch. The [checker](check_inclination.py) verifies the multipliers by rational sine bounds and repeats the same path search in the coordinates $k\alpha+\phi$ and $k\alpha-\phi$. At $b=46^\circ$ there is no three-point path. At $b=77^\circ$ there is no two-point path. The checker also records the first possible width bins for the smaller path sizes at seven inclinations. For example, if all three inclinations are at least $30^\circ$, the pivot width is at least $155^\circ$.

Run `python3 research/straddled-outsiders/check_inclination.py` from the repository root.
