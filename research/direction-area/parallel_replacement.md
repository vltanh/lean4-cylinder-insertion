# Parallel replacements at a single direction

At the eight-ring clearance \(d=2\sin(\pi/8)\), the [original classification](../../checkpoint/ledger_snapshot.json) excludes every nine-axis packing containing three parallel axes. The following replacement tests apply even when the original axes all have different directions. They extend the [replacement criterion for a doublet](../../classification/geometry/replacement.md).

## Two probes at a singleton or an endpoint

Fix a pivot axis with tangency foot at azimuth \(a\) in the plane perpendicular to its direction. Add two candidate axes of the same direction with foot azimuths \(a+45k\) and \(a+45l\) in degrees. The pairs of offsets in the checker are \((1,2),(-1,-2),(-1,1)\). In each case the two new axes and the pivot have mutual distances at least \(d\).

An outsider is an original axis whose direction differs from the pivot's. It blocks a probe if their distance is strictly below \(d\). **At most five outsiders can be compatible with both probes.** Six such axes and the three parallel axes would be a nine-axis packing at the threshold in an excluded multiplicity class. When the test is applied to a subset, it needs only the pivot and the tested outsiders. It also applies when two of the outsiders are parallel.

In the folded-angle representation a transverse foot at azimuth \(a\) has scalar projection \(\sin h=\cos(a-z)\) along a common normal at azimuth \(z\), with \(-90^\circ\le h\le90^\circ\). Shifting the azimuth by a multiple of 45 degrees gives the new folded height by reflections in the endpoints of a semicircle. For an outsider with projection \(\sin h_j\), the probe blocks only if \(\lvert\sin h_{\rm new}-\sin h_j\rvert<d\). Its signed projection must also worsen in the direction of the old clearance because that clearance was at least \(d\). Monotonicity of sine on the folded interval expresses this second condition as a linear comparison between the old and new heights.

The checker allows a Boolean blocker only when these necessary comparisons hold. For each selected pair of probes it requires at least \(q-5\) possible blockers among the \(q\) retained outsiders. The same outsider counts once when it blocks both. [Probe constraints](parallel_replacement.py)

## The two bisectors of an existing doublet

Let the original foot azimuths be \(a,b\in[0,360^\circ]\), and let \(D=|a-b|\) in this coordinate chart. The axis at \((a+b)/2\) clears both feet when \(D\ge90^\circ\). The opposite bisector clears both when \(D\le270^\circ\). Each eligible bisector needs at least two blockers among the seven outsiders. Otherwise one could delete at most one blocker, retain six outsiders and insert that bisector beside the doublet. If both bisectors are eligible, they are antipodal and together need at least three distinct blockers. Removing two outsiders and inserting both bisectors would otherwise give nine axes with four parallel. These claims include all endpoint equalities. [Bisector constraints](parallel_bisectors.py)

## Bounds and perturbations

To exclude a blocker the checker uses thresholds \(A,B\) with \(\sin A-\sin B>383/500>d\). If the two folded angles are at least \(A\) and at most \(B\) respectively, the pair cannot block. The thresholds follow from rational alternating Taylor bounds on sine and \(3.14159<\pi<3.14160\). Values at 90 degrees are exact, and oddness gives the negative arguments. Monotonicity on the first quadrant justifies the one-sided argument substitutions at the other integer degrees.

The replacement argument is applied to the original configuration at \(d\). For each eligible finite set of probes choose its actual blockers, for which the distance is strictly below \(d\). These strict distances and the strict worsening of the original signed projection persist through sufficiently small rigid rotations of the direction groups. Rotate each probe with its pivot group. Each original within-group width stays fixed. A change of azimuth chart can interchange the names of the two bisectors and leaves both tests valid. The relaxed angular systems therefore retain the chosen blockers even when the original configuration has equality or dependent triples.

For the [class 874 angular assignment](874_angles.json), take pivot 3 and retain outsiders 0, 1, 2, 6, 7 and 8. Both new feet at 45 and 90 degrees clear all six outsiders by more than 0.805 in the stored angular data. Realizing those data would give a forbidden nine-axis packing with three parallel axes. This contradiction concerns the given assignment. The full chirality class remains open. [Exact calculation](verify874.py)
