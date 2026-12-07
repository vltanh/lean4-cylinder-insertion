# A rational nine-axis packing

The [rational packing near the isolated local maximum](nine-local.json) has minimum clearance strictly greater than $0.759276792179308157$. Its integer quaternions give a direct lower-bound certificate using the 36 pair distances. The [local maximum proof](../local-nine-optimum/README.md) treats all small perturbations of the axes. The earlier [rational packing](nine-refined.json) has clearance greater than $0.759276791$. Both packings fall below the insertion threshold $\sqrt{2-\sqrt2}$.

For each nonzero integer quaternion \(q\), take the second and third columns \(p,u\) of the rotation matrix of \(q/\lVert q\rVert\). These columns are rational because the matrix is quadratic in the normalized quaternion entries. The line \(p+\mathbb R u\) is tangent to the unit sphere at \(p\). For two lines, the square of the distance is

\[
\frac{\big((p_i-p_j)\cdot(u_i\times u_j)\big)^2}{\lVert u_i\times u_j\rVert^2}
\]

when their directions are nonparallel, and \(\lVert p_i-p_j\rVert^2\) when they are parallel. The verifier checks tangency and compares each squared distance to the square of the asserted clearance using rational arithmetic. Scaling the lines by \(1+r\) gives axes of cylinders of radius \(r\) tangent to the unit ball. The clearance requirement is \(2r/(1+r)\).

From the repository root run `python3 research/packing-witness/verify.py research/packing-witness/nine-local.json`.

The [reference packing](nine.json) has clearance greater than \(1518553/2000000\). For these reference directions, a finite cover rules out the required insertion clearance throughout a closed neighborhood, allowing arbitrary feet and crossing signs. [Direction exclusion](directions.md)

A weighted projection certificate covers a larger neighborhood for the reference crossing signs. [Weighted bound](dual.md)
