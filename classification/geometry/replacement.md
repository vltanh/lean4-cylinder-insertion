# Replacing axes in one parallel class

Fix a parallel class of size two among nine axes at the eight-ring clearance \(d\). A candidate axis of its direction is determined by its equatorial tangency foot. On the equator two candidates are compatible precisely when their chord is at least \(d\), equivalently their circular separation is at least 45 degrees. A blocker is an outside axis at distance strictly less than \(d\) from the candidate. Equality is a permitted contact.

Let \(S\) be a set of \(k\) additional candidate axes compatible with one another and with the original doublet. Let \(N(S)\) be the outside axes blocking at least one member of \(S\). If \(\lvert N(S)\rvert\le k\le7\), remove the blockers and enough further outside axes to remove exactly \(k\), then insert \(S\). This gives nine axes at the same clearance with a parallel class of size at least three, which the checkpoint excludes. Thus every such \(S\) with \(1\le k\le7\) satisfies \(\lvert N(S)\rvert\ge k+1\). [Partition exclusions](../../checkpoint/ledger_snapshot.json)

If a doublet has angular separation exactly 45 degrees, its feet are adjacent vertices of a regular octagon. Apply the strict Hall condition to the candidate axes at its free vertices. After deleting any one outsider, Hall's theorem gives a matching of the free vertices to the surviving outsiders by blocking pairs. Conversely, for a nonempty set of \(k\) candidates with at most \(k\) neighbors, deleting a neighbor leaves too few to match the set. If the set has no neighbors, it has no matching even before deletion.

One may also replace the original two axes. For any six retained outsiders, their common allowed equatorial set cannot contain three points pairwise at least 45 degrees apart. Such a triple together with the retained lines would give the excluded nine-axis arrangement.

For a nonparallel outside axis, its orthogonal projection is a line \(n\cdot x=y\) in the equatorial plane, with \(n\) a unit vector. Its distance to a candidate with foot \(e(\theta)\) is \(\lvert y-n\cdot e(\theta)\rvert\). The blocker test therefore depends only on the candidate's equatorial angle and the projections of the outsiders.
