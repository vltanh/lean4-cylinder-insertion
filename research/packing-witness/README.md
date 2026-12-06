# A rational nine-axis packing

The axes in [`nine.json`](nine.json) have minimum clearance greater than \(1518553/2000000=0.7592765\). They give a packing of congruent cylinders tangent to the unit ball for common radius \(1518553/2481447\). The minimum clearance of this particular packing falls below the insertion threshold \(\sqrt{2-\sqrt2}\).

For each nonzero integer quaternion \(q\), take the second and third columns \(p,u\) of the rotation matrix of \(q/\lVert q\rVert\). These columns are rational because the matrix is quadratic in the normalized quaternion entries. The line \(p+\mathbb R u\) is tangent to the unit sphere at \(p\). For two lines, the square of the distance is

\[
\frac{\big((p_i-p_j)\cdot(u_i\times u_j)\big)^2}{\lVert u_i\times u_j\rVert^2}
\]

when their directions are nonparallel, and \(\lVert p_i-p_j\rVert^2\) when they are parallel. The verifier checks tangency and compares each squared distance to the square of the asserted clearance using rational arithmetic. Scaling the lines by \(1+r\) gives axes of cylinders of radius \(r\) tangent to the unit ball. The clearance requirement is \(2r/(1+r)\).

From the repository root run `python3 research/packing-witness/verify.py`.

For these reference directions, a finite cover rules out the required insertion clearance throughout a closed neighborhood, allowing arbitrary feet and crossing signs. [Direction exclusion](directions.md)

A local refinement of the same arrangement gives nine axes with every clearance strictly greater than $759276791/10^9=0.759276791$. The integer quaternions are verified using the same rational tangency and clearance tests. Run `python3 research/packing-witness/verify.py research/packing-witness/nine-refined.json` from the repository root. [Refined packing](nine-refined.json)
