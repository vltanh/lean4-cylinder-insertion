# An exclusion around the packing directions

Let \(u_i^0\) be the unit directions of the [rational packing](nine.json). There is no packing at clearance \(153/200\) with unit directions \(u_i\) satisfying

\[
\lVert u_i-u_i^0\rVert\le 10^{-4}
\]

for each label. Directions can be oriented and labeled to match these balls. The exclusion permits every choice of tangency feet and crossing signs.

## Clearance under direction changes

Write \(\epsilon=10^{-4}\). A rotation of least angle taking \(u_i^0\) to \(u_i\) moves any unit vector by at most \(\lVert u_i-u_i^0\rVert\). Thus each foot in a perturbed direction plane is the image of some foot in the reference plane, with displacement at most \(\epsilon\).

For a pair let \(w=u_i^0\times u_j^0\), let \(v=u_i\times u_j\), and take a rational lower bound \(b\le\lVert w\rVert\). Then \(\lVert v-w\rVert\le 2\epsilon\). When \(b>2\epsilon\), both cross products are nonzero. Their unit directions differ by at most \(2\epsilon/(b-2\epsilon)\), since

\[
\lVert v-w\rVert^2=(\lVert v\rVert-\lVert w\rVert)^2
  +\lVert v\rVert\lVert w\rVert
  \left\lVert\frac{v}{\lVert v\rVert}-\frac{w}{\lVert w\rVert}\right\rVert^2.
\]

The difference between the perturbed clearance and the corresponding reference clearance is bounded by \(E=2\epsilon+4\epsilon/(b-2\epsilon)\). The first term accounts for moving the two feet, and the second for moving the common unit normal, against a foot difference of norm at most two. At required clearance \(\delta\), the two reference feet must therefore differ in projection on \(w\) by at least \(b\max(0,\delta-E)\).

## Exhausting the foot circles

In each reference plane, fix an orthonormal basis and use its quarter-turns to parameterize the closed quadrants. Each subarc uses the rational coordinates \((1-t^2,2t)/(1+t^2)\) over a closed subinterval of \([0,1]\). A projection on \(w\) has the form \(f(t)=(a(1-t^2)+2bt)/(1+t^2)\), with derivative of the sign of \(b(1-t^2)-2at\). If the projection is nonconstant, its derivative has at most one zero inside a quadrant. Endpoint evaluations enclose the range when the derivative does not change sign inside the subinterval. When it does, the extremum on that side is bounded by \(\pm\lVert w\rVert\). The checker rounds projections outwards by integer division and bounds the cross-product norms by integer square roots.

Make one vertex for each foot subarc at each axis. Join two vertices on different axes if the upper bound on the absolute difference of their projections reaches the pair threshold. A packing would give a clique selecting one subarc on each axis. The search branches over every available subarc of an axis and intersects the remaining candidate sets with its compatible subarcs. It finds no such clique. The search uses exact integer and rational arithmetic and has no dependence on the solver used to discover the reference packing.

From the repository root run `python3 research/packing-witness/exclude_directions.py`.
