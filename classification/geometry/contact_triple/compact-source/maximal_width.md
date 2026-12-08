# Stationarity at a longest common arc

Choose a feasible configuration with W as large as possible, where the parallel triple occupies angular positions 0°,45°,W, and all six remaining lines allow the whole equatorial interval [0,W]. Such a maximum exists: one can fix the six outsiders and maximize over rigid rotations and W in the compact interval [90°,135°] with all three vertical clearances at least δ. Distances are upper semicontinuous, so feasibility is closed. A feasible coincidence between an outsider direction and the vertical, or between two outsiders, belongs to a previously excluded parallel partition. Every feasible triple segregates, all its outsiders are on the lower-projection side, and each complementary open cap has length greater than 135°, so checking these three vertical feet indeed guarantees the entire interval. At the maximum both endpoints are attained. The coarser case computations give W≤105° for every surviving representative.

For an outsider write n=(cos a,sin a,0), h=z×n, u=h sin b+z cos b, p=n cos g+(h cos b−z sin b)sin g, y=cos g. Its allowed cap has center a+π and half-width t=arccos(δ−y). Since t≥45°, y≥δ−cos 45°>0, so there is a smooth, unique oriented horizontal n locally. Rotating the six outsider axes rigidly by an infinitesimal angular velocity ω changes a and y by

    a' = ω_z − (ω·h)cot b,
    y' = −(ω·h)sin g/sin b.

These follow from u'=ω×u, p'=ω×p and n'=h a'. Hence the left and right endpoint velocities are ω_z+(ω·h)λ_L and ω_z+(ω·h)λ_R, with

    λ_L = (sin g/sin t − cos b)/sin b,
    λ_R = (−sin g/sin t − cos b)/sin b.

If L and R are the active left- and right-endpoint observer sets respectively, the directional derivative of width is the minimum of the right endpoint velocities minus the maximum of the left ones. An increase in this width yields a feasible rotated triple, by moving the endpoints and placing the middle vertical foot at 45° from the left endpoint. Local maximality therefore implies that the two convex hulls of planar vectors {λ_L h : L active} and {λ_R h : R active} intersect. Disjoint finite convex hulls admit a strict separating linear functional, which would give an increasing direction.

All active horizontal normals lie in a sector of angular width below 180°. Indeed n·(1,0,0) and n·(0,1,0) are both at most 1−δ, which gives the sector [π−arcsin(1−δ),3π/2+arcsin(1−δ)]. Distinct active lines cannot have the same normal. If active at the same endpoint their values of y coincide. If one is left-active and the other right-active, feasibility of both endpoints implies cos(−a)=cos(W−a), so again their y values coincide. Coincident horizontal projected lines put both axes in one vertical plane; nonparallel lines in that plane intersect. Parallel outsiders are previously excluded.

If an outsider U supplies both endpoints, its t equals W/2≤52.5°. In particular y=δ−cos t<δ/2, so |sin g|>sin t and its two real coefficients λ_L,λ_R have opposite signs. If U is the only active observer, its two different collinear vectors cannot intersect. If exactly one other outsider V is active, it cannot supply both endpoints (the normals of two observers supplying both would be equal). Suppose V is active at the left only. The right vector of U cannot lie on the segment joining U's left vector and V's left vector. If V's vector is nonzero, the two horizontal bearings are linearly independent and only U's left vector of the segment lies on U's line. If V's vector vanishes, the segment ends at zero and does not reach the opposite ray. The right-only case follows by symmetry.

There are consequently just two possibilities, allowing overlap for a conservative classification.

1. Two distinct observers, one at each endpoint, have stationary coefficients λ_L=λ_R=0 on their respective sides. Distinct horizontal bearings force this when the two singleton gradient hulls meet. The necessary equality for an observer adjacent to endpoint θ is cos b sin(θ−a)=sin g, both for left and right. The roles can be ordered by |g| after reflection exchanging the endpoints.
2. At least three distinct outsiders are active. After reflecting across the vertical bisector when needed, choose two distinct left observers and a third distinct right observer. This is always possible, since at least three observers are in the union of the two nonempty active sets; reverse their names before choosing when one side has more observers. The two left observers can be ordered by |g| by relabeling.

In either case horizontal reflection can independently impose b≤π/2 on the first selected observer. In the second case the two designated left observers are independent axes. The four other cells must include a third distinct cell whose right-contact mask permits the same W. Once its lowest jointly possible width bin is chosen, the remaining three outsiders must allow that bin. All pairwise distance tests are repeated on the pose grid.

The two-observer branch is empty. The three meshes N=64,128,256 retained respectively 3,432, 173 and zero ordered pairs. The last search reached 1,078 eligible child pairs and 840 nontrivial groups. It needed only the distance and four-clique tests after the two stationary conditions.

~~~sh
g++ -O3 -std=c++17 -mbmi2 -mpopcnt -fopenmp extreme.cpp -lgmpxx -lgmp -o extreme
OMP_NUM_THREADS=2 ./extreme 64 0 ex64_0_stat.dat stat
OMP_NUM_THREADS=3 ./extreme 128 0 ex128_0_stat.dat stat ex64_0_stat.dat
OMP_NUM_THREADS=3 ./extreme 256 0 ex256_0_stat.dat stat ex128_0_stat.dat
~~~

A separate sparse implementation recreated the last result with 1,078 eligible child pairs and 840 nontrivial groups.
