# Two axes at most in a direction cap of slope $10^{-16}$

Let $d=\sqrt{2-\sqrt2}$, $r=765361/10^6$, and $t=153/200$. The parallel-triple certificates exclude a triple at the modified clearance $r$ if its three vertical feet still have angular separation at least $45^\circ$. This gives an explicit direction cap at the original clearance $d$. The argument uses the historical source bundle at commit `ce912f9109da7e102ef6c5e5450994ab5226ca81` as indexed in the [import record](../../IMPORT_STATUS.md).

## Snap three directions

Take a cap of slope $s=10^{-16}$ about $N$ containing three directions. By the [four-axis cap bound](four_cap.md) the remaining six directions lie outside the cap of slope $1/(2\cdot10^9)$ about $N$. For any outsider direction $v$ and any of the three directions $u_i$ oriented toward $N$, both $\|N\times v\|$ and $\|u_i\times v\|$ exceed $1/(2.1\cdot10^9)$. Their unit common normals differ by at most $2.1\cdot10^9s$, by the squared-norm identity in the four-cap proof.

Intersect the three lines with $N^\perp$, radially project the intersections to the unit circle and start the order after the largest gap. Turn the feet forward by $0,2s^2,4s^2$. The largest gap was at least $2\pi/3$; as in the four-cap proof the new feet have gaps at least $\pi/4$ and have moved less than $5s^2$ from the original intersections. Every outsider clears every new vertical by at least
$$
 d-5s^2-(2+s^2/2)(2.1\cdot10^9)s>r.
$$

The outsiders may be taken to have pairwise distinct directions while retaining clearance greater than $r$. In each originally parallel outsider class orient the common unit direction $u$ alike. Replace it at its foot $p$ by $u\cos\epsilon+(u\times p)\sin\epsilon$. For two feet $p,q$ of that class the leading term of the cross product of the new directions is $\epsilon(p-q)$. Hence their distance tends to the original chord $\|p-q\|\ge d$. The remaining pair distances are continuous at their original nonparallel directions. A sufficiently small positive turn preserves the strict slack for every pair involving an outsider.

## Normalize the triple at the lower clearance

Apply the original split and segregation proofs with $r$ in each cross-clearance hypothesis. Retain the exact $45^\circ$ internal spacing. The following are the threshold-dependent steps.

- The three-foot altitude and segregated-partner estimates in `classification/projected_signs/projection_classification.md` use $2r>3/2$, $2r>\sqrt2$, $r>\sin49^\circ$, $\cos(38^\circ)\sin(76^\circ)<r$, and $2\arccos(r-1)<208^\circ$. The `geometry/one_isolate` argument still places the three candidate isolating lines in its recorded domain: the half-span exceeds $0.870$, the opposing cap radius is below $1.020$, and $0.120<y<1.000-0.765$ implies $1.333<|g|<1.452$ with the tighter bound $y\le1-r$. Its graph uses $t$.
- For a splitter, the `geometry/four_splitters` proof uses $\cos(21\pi/64)<2r-1$, $\cos(54\pi/128)>1-r$, $\cos(72\pi/128)<r-\cos(\pi/8)$, and $\sin(17\pi/64)<r$ to give the recorded outsider and isolated-foot ranges. Its graph tests use $t$. Thus all splitters isolate the same foot and at most two lie on either side of the equatorial plane.
- Shrinking the other two vertical feet to $45^\circ$ preserves every permitted cap, as in `geometry/triple_normalization.md`. In a split their opposite foot angle $z$ satisfies $45^\circ+2\arcsin r>144^\circ$ and $z\le202.5^\circ$. The complete bins 13–18 of `geometry/triple_subcases/three_axis_scan.md` and `geometry/triple_next/general_split.md` continue to cover this interval, including the clipped $144^\circ$ endpoint. Their height and pair tests use $t$; the exclusion of all splits follows with the same stored graphs.
- In the segregated case the complementary forbidden arc has width $2\arccos(1-r)>152^\circ$. In the large-gap alternative the two containing foot caps have radius $\rho=\arccos(r+\cos82^\circ)<26^\circ$, and $3\sin^2\rho<r^2$ excludes three outsiders per cap. The compact triple at $0^\circ,45^\circ,90^\circ$ therefore remains valid.

## Maximize the common interval at $r$

With the six now pairwise nonparallel outsiders fixed as a rigid assembly, maximize the permitted equatorial interval $W$ over its rotations and equatorial phase, using cross-clearance $r$. Work on $90^\circ\le W\le135^\circ$ and impose clearance for the entire interval. The feasible set is compact because clearance is upper semicontinuous, also for parallel limits. At $135^\circ$, insert four exact $45^\circ$-spaced verticals and retain any five nonvertical outsiders. At most one outsider is vertical, and it can be discarded in this construction. The general four-anchor theorem gives a contradiction because $r>t$.

A vertical outsider at any maximizing assembly would give four vertical feet with mutual chords at least $r$, and five nonvertical outsiders. Their four angle gaps are at least $\pi/4-2(d-r)$. Repair the four feet in cyclic order by $0,2(d-r),4(d-r),6(d-r)$ after their largest gap. The resulting exact $45^\circ$-spaced anchors still clear the five outsiders by at least $r-6(d-r)>t$. Hence this possibility is also excluded by the general four-anchor theorem.

Each endpoint of a maximizing interval must now be active, and the active cross-clearances equal $r$. The source proof in `geometry/contact_triple/maximal_width.md` differentiates the cap endpoint determined by $\cos(\theta-a)=y-r$. The constant disappears upon differentiation. Consequently the same maximizing-width classification gives either distinct stationary endpoint observers, or at least three distinct active observers, on the chart $90^\circ\le W\le105^\circ$. Distinct active lines cannot share a normal, since their projected lines would then coincide and the two nonparallel axes in the resulting plane would intersect. For an observer at both endpoints the proof uses $r/2<\cos(52.5^\circ)$. On either higher-width chart the recorded alternative with a blocker at $-45^\circ$ follows from the general four-anchor theorem at $t$: with at most one blocker, discard it and retain five outsiders clearing the four exact verticals at $r$.

## Transfer the finite contact tests

The seven executables in `geometry/contact_triple/compact-triple-certificate.zip` used by `replay_compact.sh` all take their exact-contact lower and upper bounds from $0.76536$ and $0.76537$, rounded outwards. They bound both endpoint contacts and the blocker contact using this same interval, and $r$ belongs to its interior. Their ordinary pair tests use $t$. The independent archived plain check for the combined 42–43 sector uses the same band. The stationary equation is $\cos b\,\sin(\theta-a)=\sin g$. The derivative tests using three observers use the same endpoint velocities, so they also apply at $r$. In the final three-observer chart the required left-bearing interval is $225^\circ\le a_U\le360^\circ-\arccos(1-r)<286.875^\circ$. The archive runs the complete azimuth cells numbered 40 through 50, up to $286.875^\circ$. All terminal decisions exclude their cells. This contradicts the snapped configuration.

Run `python3 research/direction-caps/three_cap.py` for the rational constant checks. Passing `--archive PATH` also checks the archived source digest the contact bands, the five terminal cores, and the hashes and zero results of all 222 terminal chunks. This argument reuses the historical finite exclusions at their implemented thresholds.

## Source-only replay

The [source manifest](three_sources.sha256) pins the twelve C++ programs, the four scripts from the compact certificate, and their geometric notes. Each compact source member matches its original ZIP manifest. The projected-sign altitude proof is already present in [the sign-classification notes](../../classification/projected_signs/projection_classification.md). The split programs and the compact programs have no generated-header dependencies.

Use a C++17 compiler, GMP headers and libraries, OpenMP, Python 3, and an x86 processor with BMI2 and POPCNT. From the repository root run

```sh
python3 research/direction-caps/replay_three_cap.py --stage all --work /tmp/three-cap-replay
```

This builds the 16 four-splitter charts, runs the one-isolate graph and the normalized split bins, and regenerates the compact contact cores and their final disjoint partitions. It checks each terminal decision. The full computation is substantial. The `audit`, `compile`, `prelim`, `split` and `compact` stages can also be run individually. The [four-cap proof](four_cap.md) lists the independent four-anchor replay. This stronger cap uses the historical terminal exclusions; the quick arithmetic audit checks the constants and the preserved source files.

An [algebraic proof](three_cap_algebraic.md) gives a smaller positive radius directly from the exact multiplicity exclusions.
