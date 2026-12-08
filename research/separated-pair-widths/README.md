# Two parallel pairs in sign classes 27 and 179

Nine tangent axes at clearance $2\sin(\pi/8)$ cannot realize either sign class with exactly two parallel pairs. The seven-direction projection and restriction checker give the following counts. [Certificate table](certificates.json)

| Sign class | Projected frames | Direct exterior-count exclusions | Frames covered by inherited and terminal restrictions | Terminal determinant words |
| ---: | ---: | ---: | ---: | ---: |
| 27 | 126,124 | 73 | 126,051 | 376 |
| 179 | 130,858 | 86 | 130,772 | 520 |

Let $h_A,h_B$ be the half-widths of the minor arcs joining the feet of the two pairs. Project the four feet onto the unit normal common to their directions. In each terminal layout, the crossing digit for the two pairs says that the intervals of projected feet are disjoint. The minimum clearance between the pairs is at most $\cos h_A+\cos h_B$. Indeed, orient the common normal from the lower interval toward the upper one. The smaller projection in the upper pair is at most its average, which is the projection of a midpoint vector of length $\cos h_A$. The same argument for the negatives of the lower feet gives the second term. [Common-normal coordinates](../two-pair-refinement/mutually_exterior.md)

In every terminal word both pairs straddle four singleton axes. Hence $h_A,h_B>62^\circ$. The exterior signs at one pair give a half-width above $76^\circ$. In each class the two strengthened layouts interchange the wide pair. The cosine sum is at most $\cos 62^\circ+\cos 76^\circ<7653/10000$, contradicting the relaxed clearance used by the projection. The checker verifies the trigonometric comparison with rational upper bounds. [Four-straddler width bound](../straddled-outsiders/width_bands.md) · [Exterior sign inference](../straddled-outsiders/exterior_signs.md) · [Width check](../two-pair-refinement/separated_width.py)

Run `python3 research/separated-pair-widths/replay.py --workers 4` from the repository root to regenerate the projected orders, replay the width bands and verify every restriction.
