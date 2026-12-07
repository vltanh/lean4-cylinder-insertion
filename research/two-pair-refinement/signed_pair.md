# Two nested parallel pairs with five singleton directions

Let parallel pair A straddle pair B. Use B's direction as the vertical and let its foot separation be $2h$. For each registered determinant word, the primary verifier first infers the width type of B and computes the unordered counts of exterior signs. The width type gives $h\ge76^\circ$. B has at most two positive and three negative exterior feet. Two positive feet require $h>80.625^\circ$, and three negative feet require $h<87^\circ$. These statements give the following closed covers of the half-width. [Exterior signs](../straddled-outsiders/exterior_signs.md) · [Sign capacities](../straddled-outsiders/exterior_capacity.md)

| Exterior sign counts | Positive feet | Half-width cover |
| --- | ---: | --- |
| 2 and 3 | 2 | 80°–87° |
| 1 and 3 | 1 | 76°–87° |
| 2 and 2 | 2 | 80°–90° |
| 1 and 2 | 1 or 2 | 76°–90° |

The two A feet have opposite exterior signs, share one bearing and inclination, and have independent phases. Their minor phase difference is at least 99° because A straddles B. It is at least 152° in the layouts with that width type. Each of the five singleton directions can have its own bearing, inclination and foot phase. The meridional coordinates and coarse boxes are those of the mixed-incoming proof. [Coordinate construction](../straddled-outsiders/mixed_incoming.md) · [Width inference](../foot-triangle-cells/cap_catalogue.md)

Reflection in the plane perpendicular to B fixes its feet and changes the incoming inclination $b$ to $180^\circ-b$. It sends a straddled foot to the opposite meridional branch, leaving its phase fixed. For an exterior foot it preserves the sign and reflects the phase about its signed 90° center. The signs of nonpivot crossings reverse, and crossings measured using the fixed vertical are preserved. Both global crossing and determinant senses are enumerated. Thus the incoming inclination can be restricted to the closed lower half of its interval. If A and B both straddle a singleton C, the nested tilt bound also gives $\sin b<0.4845\sin D_{AC}\le0.4845$. [Nested tilt bound](nested_pivots.md)

For a straddled outsider its physical normal bearing lies between −41° and 41°. For an exterior outsider the bearing lies between 49° and 131°. Their difference in that order lies strictly between 0° and 180°. The determinant of the pivot, straddled and exterior directions is therefore positive in the physical coordinates. Whenever this determinant bit is fixed, the checker can rule out an incompatible exterior sign before choosing the straddled box.

For an A endpoint with foot $p_i$ and direction $u$, and a singleton with foot $q$ and direction $v$, the oriented numerator is $D_i=(p_i-q)\cdot(u\times v)$. If both crossings have sign $s$, they give $s(D_0+D_1)\ge2d\lVert u\times v\rVert$ with $d=7653/10000$. Opposite signs give the analogous inequality for the signed difference. Both endpoints use the same incoming direction in the calculation. The two individual inequalities, the relevant tilt inequalities and every fixed triple determinant remain necessary in each refined tuple. A varying determinant bit is allowed either sign throughout. [Interval implementation](signed_pair.cpp)

The search partitions the initial A placements by index. It assigns the five singleton boxes in order of the number of choices left, retaining the allowed positive count. It bisects the widest independent coordinate of a surviving tuple. Splitting A's bearing or inclination applies to both feet. A surviving box at the resolution limit fails the replay. The primary verifier separately regenerates every projected frame, verifies that its sign counts and fixed determinant bits match the registered family, and checks the other frames against their inherited certificates.

Run `python3 research/two-pair-refinement/signed_pair.py --workers 4` to replay the registered layouts.
