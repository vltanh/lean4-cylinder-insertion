# A single strict generic test equivalent to eight-ring insertion

Let $y_*=2-\sqrt2$ be the required **squared** clearance, and define
$$
 P(y)=y^2-4y+2,\qquad \tau=2^{-2^{122}}.
$$

**Theorem.** Nine unit-sphere tangent lines of pairwise distance at least $\sqrt{y_*}$ exist if and only if the following strict system has a real solution. Choose nine generic tangent lines and a number $0<y<1$ such that every pair has squared distance strictly greater than $y$ and
$$
                     0<P(y)<\tau.
$$
Equivalently the one fixed generic clearance test is strict separation above $\sqrt{2-\sqrt{2+\tau}}$. Its sign classes can be tested separately. A witness in any class proves physical insertion. Exclusion of all classes disproves it. In the positive direction the proof need not produce an endpoint packing with the same nondegenerate signs.

The scale $\tau$ is chosen from the degrees and coefficient bounds of the physical problem. The geometric threshold $127031/165974$ in the [boundary proof](boundary-cycles.md) is much easier to write as a rational number. A witness at that latter threshold alone would give a lower bound on clearance.

## Bounding the minimum of a polynomial on physical configurations

Fix the first orthonormal frame by a rotation. Represent each of the other eight frames by a quaternion, designating one of its four coordinates as a pivot. A unit quaternion has a nonzero coordinate of largest absolute value. Divide by that coordinate, so the pivot equals one and the three remaining coordinates belong to $[-1,1]$. Quaternion rotations are invariant under this scaling. The finitely many choices of pivots cover every configuration, including half-turns and parallel lines.

Within each choice, write $H_i$ for the squared quaternion norm, and $P_i,U_i,M_i$ for the three numerator columns of its rotation matrix, in foot, direction and moment order. Their common denominator is $H_i>0$. The first frame uses the identity. The columns' entries and $H_i$ have degree at most two and sum of absolute coefficients at most four. This follows directly from the diagonal expressions $a^2\pm b^2\pm c^2\pm d^2$ and the off-diagonal expressions $2(ab\pm cd)$ and their permutations.

For a pair set
$$
 H=H_iH_j,\qquad B=U_i\cdot U_j,\qquad
 A=M_i\cdot U_j+U_i\cdot M_j.
$$
Its physical squared distance is at least $y\ge0$ exactly when
$$
  2(H-P_i\cdot P_j)-yH\ge0,
  \qquad A^2-y(H^2-B^2)\ge0.
$$
The first inequality bounds the squared foot chord. For skew directions the second is the squared common-normal test and already implies the first. For parallel directions the second is automatic and the foot chord equals the line distance.

Use the 48 inequalities bounding the quaternion coordinates, these 72 pair inequalities, and the three inequalities $y\ge0,\ 1-y\ge0,\ P(y)\ge0$. This gives a compact basic closed set in 25 real variables with 123 integer polynomial constraints. On this set $P(y)=0$ exactly at the target $y_*$. The total degree of every input polynomial is at most nine. For the largest expression the sum of absolute coefficients is bounded by
$$
 96^2+16^2+48^2=11776,
$$
since the corresponding bounds on $A,H,B$ are 96, 16 and 48. All the other expressions, including the objective $P$, also have coefficient magnitudes at most $2^{14}$.

We use Theorem 1 of Jeronimo, Perrucci and Tsigaridas. For a compact connected component in $n$ real variables with $m$ integer polynomial constraints, maximum coefficient magnitude $H_0$ and even degree bound $D$ on constraints and objective, their nonzero minimum has absolute value at least
$$
 \left(2^{4-n/2}\max(H_0,2n+2m) D^n\right)^{-n(2D)^n}.
$$
[Published theorem](https://doi.org/10.1137/110857751) · [Theorem 1, p. 2](https://arxiv.org/pdf/1112.0544#page=2)

Here use $n=25$, $m=123$, $H_0=2^{14}$, $D=10$. The base has binary logarithm less than 128, since $10^{25}<2^{100}$ and $2n+2m<2^{14}$. The exponent $25\cdot20^{25}<2^{115}$ follows from $20^5<2^{22}$. Thus the nonzero minimum of $P$ on any such component is strictly greater than $2^{-128\cdot 2^{115}}=\tau$. Components of a compact set are closed and hence compact. This is a uniform bound for every pivot choice.

## Both implications

Given a physical packing at the target, choose $y<y_*$ sufficiently close that $0<P(y)<\tau$. The [perturbation theorem](perturbation.md) gives a generic packing strictly above $\sqrt y$. If strict generic chart coordinates are required, the chart with scalar quaternion coordinate one is dense in rotations. The finitely many strict conditions persist in that chart.

Conversely a strict witness at such a $y$ belongs to a compact physical chart above. On the connected component containing it the minimum of $P$ lies in $[0,P(y)]$. This is below $\tau$, so the minimum is zero and attained. Its minimizer is a physical packing at the required clearance. No assertion about the clearance attained by the original strict witness enters this argument. The fixed-threshold formulation follows since $P$ decreases on $[0,1]$ and $2-\sqrt{2+\tau}$ is the root of $P(y)=\tau$ in that interval.

## Compact SMT input

Let $e_0=1/2$. Introduce 122 real variables with $0<e_i<e_{i-1}^2$ and require $0<P(y)<e_{122}$. These strict constraints are equivalent, after existentially quantifying the $e_i$, to $0<P(y)<\tau$. The upper bound follows by induction. Conversely put $e_i=\lambda e_{i-1}^2$ with a common $0<\lambda<1$ tending to one. Then $e_{122}$ tends to $\tau$ from below, so it can be made larger than any specified $P(y)<\tau$. This represents the test using small integer coefficients and the 24 geometric variables of the [generic query](search.md). The generator also states the immediate consequence $P(y)<1/256$ so that a pinned witness far below the target can be rejected without processing the full chain. Solver time on an unrestricted instance remains a separate issue.

From the repository root, generate the decision instance for class 897 with

```sh
python3 research/generic-nine/emit_smt.py --decide-insertion \
  --masks classification/chirality/mirror-classes.txt --class-id 897
```

Omitting both class options generates the unrestricted decision instance. The six whole-class exclusions still apply: for $s=127031/165974$, direct rational arithmetic gives $P(s^2)>2^{-100}>\tau$. Every feasible search value thus has $y>s^2$. The remaining 1,018 class decisions, or equivalently the single unrestricted decision, remain open.
