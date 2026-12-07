# Three axes at most in a small direction cap

At clearance $d=\sqrt{2-\sqrt2}$, a projective direction cap of slope $s=1/2000000000$ contains at most three axes of a nine-line packing.

Suppose four axes lie in the cap about $N$. Orient their directions toward $N$. By the [five-axis cap exclusion](five_cap.md), each of the other five directions $v$ has $S_0=\|N\times v\|>1/\sqrt{250000^2+1}>1/251000+s$. For a cap direction $u_i$ we have $\|u_i-N\|\le s$, hence $S_i=\|u_i\times v\|>1/251000$. The normal comparison in the five-axis proof gives $\|n_i-n_0\|\le251000s$.

Intersect the four cap lines with the horizontal plane through the origin. Their section points $x_i$ have radii between one and $1+s^2/2$ and mutual distances at least $d$. After radial projection to the unit circle, successive azimuth gaps are at least $\pi/4-2s^2$. Start immediately after the largest gap and turn the four points forward by $0,2s^2,4s^2,6s^2$ respectively. The largest gap started at least $\pi/2$ and still exceeds $\pi/4$. Each other gap gains $2s^2$. The four resulting feet $y_i$ have circle spacing at least $\pi/4$ and $\|x_i-y_i\|<7s^2$.

An outsider foot $p$ satisfies $|(x_i-p)\cdot n_i|\ge d$. Its clearance to the new vertical line at $y_i$ is bounded below by
$$
 |(y_i-p)\cdot n_0|\ge d-7s^2-(2+s^2/2)251000s>153/200 .
$$
The five outsiders retain their original mutual clearances. This contradicts the [four-parallel certificate](../../classification/geometry/quadruple.md). That verifier permits arbitrary mutual directions among the five outsiders and uses $153/200$ for the projected and pairwise tests. It resolves 248 of 250 anchor boxes on the first grid. The two refined grids resolve the other two boxes.

Run **python3 research/direction-caps/four_cap.py** for the rational bounds and the 250 archived box decisions. The four-parallel certificate provides the commands for recomputing its clique searches.
