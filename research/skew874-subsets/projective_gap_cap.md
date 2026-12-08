# A projective cap of slope 1/20 is excluded

The eight-axis theorem in [the projective-cap calculation](projective_cap.md) also holds with slope $s=1/20$. The projected chord bound becomes $\delta=7653/10000-4s^2=7553/10000$. Every foot gap exceeds $44.370^\circ$, each endpoint drifts by at most $4.410^\circ$ from its nominal octagon azimuth, and the four coarse bearing radii become $30^\circ,64^\circ,71^\circ,73^\circ$. The exact rational comparisons in [check_gap_constants.py](check_gap_constants.py) give these bounds by the same chord and signed-normal estimates.

In the coarse test 20 of the 1,290,240 orientation and placement assignments survive. For each of these, write the eight cyclic gaps as $44.370^\circ+x_i$ in cyclic order. Their nonnegative excesses sum to $5.040^\circ$. Set $k_i=\lfloor x_i/1.008^\circ\rfloor$. Then $\sum k_i\le5$. The checker enumerates all 1,287 possible integer tuples per assignment, replacing each $x_i$ by its closed grid interval, and bounds any consecutive gap sum both directly and via its complementary sum. For a pair, let $[l,h]$ enclose the forward separation of its endpoints in increasing order of positions. Its shorter separation is at most $\min(h,360^\circ-l,180^\circ)$. The cosine table bounds the chord length from above and hence bounds the angular error between the signed normal and the slope bearing by a rounded-up arccosine. The signed normal itself is bounded by adding the two endpoint azimuth intervals, taking their mean, then translating by the known half-turn offsets as in the projective-cap proof. All angles supplied to the determinant tests are rounded out to half degrees. Every refined representative has a center in one turn and radius below $80^\circ$ including endpoint rounding, so the same five lifts cover every difference constraint.

The integer computation rejects all 25,740 refined cells. The one-negative-edge limiting family survives both the coarse test and the refined cell containing the regular octagon. From the catalogue directory run

```sh
python3 check_gap_constants.py
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all check_projective_gap_cap.cpp -o /tmp/cylinder-874-gap-cap
/tmp/cylinder-874-gap-cap
```
