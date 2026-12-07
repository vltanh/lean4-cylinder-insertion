# All one-line repairs of a 35-pair control are excluded

In [this nine-line arrangement](one-bad-pair.json), 35 of the 36 pair distances exceed $0.7653799>d=\sqrt{2-\sqrt2}$. The sole exception is pair $(3,8)$, with distance about 0.60551. Either endpoint can be removed to leave a valid eight-line packing. Removing line 8 gives eight feet whose vector sum has squared norm greater than $1.047$. No ninth tangent line can be inserted into either packing, even at clearance $0.76536$, and this exclusion persists in a neighborhood of both controls.

Fix the first line by a global rotation. Form relative quaternions $q_i=\bar q_0 q_i^{\mathrm{raw}}$, then divide each by its largest absolute coordinate. Allow all four homogeneous coordinates of each of the other seven axes to move independently from this representative by at most $1/256$ after deleting line 3, or by at most $1/64$ after deleting line 8. The [checker](blocked_extensions.py) encloses the rational centers on an outward-rounded grid of step $2^{-20}$ before adding each perturbation radius. The boxes include every original shape in these neighborhoods. Quaternion signs and positive rescalings representing the same line can be chosen freely.

The [bounded outsider chart](README.md#bounded-coordinates-for-the-seven-remaining-axes) puts the ninth axis at $(w,x,y,1)$ with $|x|\le1$ and $|w|,|y|\le4$, using its separation from the first foot at clearance $0.76536$. Subdivide the widest of these three intervals. At each box, form interval bounds for the relative quaternion $(W,X,Y,Z)$ from every retained line to the candidate. The foot chord squared is $4(X^2+Z^2)/(W^2+X^2+Y^2+Z^2)$. For nonparallel directions the squared line distance is
$$
4\frac{Z^2}{W^2+Z^2}\frac{X^2}{X^2+Y^2}.
$$
Both fractions are monotone in their two squared arguments. An axis excludes the whole box if either upper bound is strictly below the required squared distance. The skew test is used only when both denominators are certified positive. All tests and bisections use integer arithmetic.

Run **python3 blocked_extensions.py**. The two covers terminate after 1,369 and 2,315 boxes, respectively. Changing any other single line in the original control leaves the exceptional pair fixed.

After line 8 is removed, the [centroid control](centroid_instances.md) supplies a single rational foot whose distance from each of the eight lines exceeds 0.7669. The [bearing checker](fixed_foot_bearings.md) excludes every direction through that same foot using only lines 4 and 5.
