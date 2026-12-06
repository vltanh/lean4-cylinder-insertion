# An integer proof for five singleton directions

Consider the signed five-singleton pattern `33333-0000001101` with determinant word 48. Each direction has four incident common normals. Their eight oriented rays on the transverse unit circle break it into eight closed sectors. Every tangency foot belongs to at least one such sector, including a foot lying on a boundary. This pattern occurs in 56,057 of the 187,072 projected assignments for the nine two-doublet labels in the certificate table. [Two-doublet coverage](README.md)

Write \(p_i\) for foot \(i\), and \(h_i(n)=90^\circ-\angle(p_i,n)\) for its height angle at an incident unit normal. For two oriented normals \(n,m\) at this foot the spherical triangle inequality gives
\[
 |h_i(n)-h_i(m)|\le\angle(n,m),\qquad
 |h_i(n)+h_i(m)|\le180^\circ-\angle(n,m).
\]
The second bound uses \(h_i(-m)=-h_i(m)\). Orient the four normals of each star into the semicircle specified by the determinant word. The angle between two of these representatives is the difference of their ordered angular coordinates. The signed height angles and coordinate differences therefore enter these inequalities linearly.

Use all unconditional affine inequalities of the angular model. They enforce the ordering of the common normals, spherical-triangle inequalities and the weighted facing-angle bounds from clearance. Add the two inequalities above for every pair of incident normals. Retain just the sector disjunctions for feet 0, 3 and 4. Each disjunct places the foot between consecutive rays and expresses all four of its heights as affine functions of its position. These three choices give \(8^3=512\) systems of affine inequalities. Every putative configuration satisfies at least one of them. [Angular model](../three-doublets/enhanced.py) · [Facing-angle bounds](../three-doublets/fine_table.py)

Express every comparison as \(a\cdot x+b\le0\), splitting equalities into both weak inequalities. The checker divides each row by the greatest common divisor of its coefficients, then sorts the rows. There are 499 unconditional rows and 613 distinct rows after including the sector inequalities. Each entry of the certificate is a list of row indices with positive integer multipliers. The checker adds the corresponding rows and verifies that all variable coefficients cancel and the constant term is positive. A system containing every row of such a sum would imply \(b\le0\) for this positive integer \(b\).

The 25 recorded sums contain 639 nonzero multipliers altogether. The checker verifies that at least one complete sum is available in each of the 512 sector choices. The standalone command below also regenerates the facing-angle weights with exact fractions. It requires only the Python standard library. [Integer checker](five_singletons.py) · [Integer multipliers](five_singletons.json)

```sh
python3 research/two-doublet-coverage/five_singletons.py
```
