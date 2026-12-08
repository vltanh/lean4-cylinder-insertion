# Signed distance bounds around 1,018 direction tuples

In each of the 1,018 open all-skew primary classes, the [direction catalogue](skew-directions.json) supplies a tuple of nonzero integer vectors whose determinant word survives the indicated combinatorial tests. With those directions and that signing, the minimum of the 36 line distances is strictly below $74/125=0.592$, for every choice of tangency feet. Even if each oriented unit direction is moved independently through any chord of length at most $1/100$, the minimum remains strictly below $3/4$. These neighborhoods cover portions of the primary cells.

Let $a_i$ be the integer directions, $L_i=\|a_i\|$, and $s_{ij}$ the prescribed symmetric crossing signs. For nonnegative weights $c_{ij}$ define
\[
 B=\sum_{i<j}c_{ij}\|a_i\times a_j\|,\qquad
 V=\sum_i\left\|\sum_{j\ne i}c_{ij}s_{ij}(a_i\times a_j)\right\|,\qquad
 H=\sum_{i<j}c_{ij}L_iL_j .
\]
If the axes have clearance $D$ and unit tangency feet $p_i$, then
\[
 D\|a_i\times a_j\|\le s_{ij}(p_i-p_j)\cdot(a_i\times a_j).
\]
Multiply by $c_{ij}$ and sum. Gathering the coefficient of each $p_i$ and applying Cauchy–Schwarz gives $DB\le V$. The inequality on a parallel pair remains valid since its cross product is zero.

For a perturbed unit direction $u_i'$, replace $a_i$ by $L_i u_i'$. If $\|u_i'-a_i/L_i\|\le\delta$, the change in each cross product has norm at most $2\delta L_iL_j$ by bilinearity and the triangle inequality, using unit vectors for both the original and perturbed directions. The full denominator drops by at most $2\delta H$. Each edge contributes at both endpoints to $V$, which increases by at most $4\delta H$. Thus
\[
 D(B-2\delta H)\le V+4\delta H.
\]
The [integer edge weights](direction-duals.json) give $B-2\delta H>0$ and $4(V+4\delta H)<3(B-2\delta H)$ at $\delta=1/100$ for every label. Two labels use a second set of weights to certify the sharper center bound. Homogeneous integer coordinates allow the [checker](check_duals.py) to bound every Euclidean norm by integer square roots with outward rounding.

Run `python3 research/skew-direction-controls/check_duals.py` from the repository root.
