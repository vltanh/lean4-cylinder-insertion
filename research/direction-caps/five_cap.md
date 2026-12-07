# Four axes at most in a small direction cap

At the eight-ring clearance $d=\sqrt{2-\sqrt2}$, every projective direction cap of slope $s=1/250000$ contains at most four of the nine axes. This excludes a full neighborhood of a five-parallel limit, including the vertical limit of the five-axis subdivided tetrahedron support.

Suppose five directions lie in the cap about $N$. Use $N$ as vertical and give each direction $u_i$ positive vertical component. The [six-axis cap exclusion](README.md) puts each of the other four directions outside the cap of slope $1/40$ about $N$. Thus for any outsider direction $v$,
$$
 S_0=\|N\times v\|>1/\sqrt{1601}>1/41+s,\qquad S_i=\|u_i\times v\|\ge S_0-s>1/41,
$$
because $\|u_i-N\|\le s$. If $n_0=(N\times v)/S_0$ and $n_i=(u_i\times v)/S_i$, the identity
$$
 \|(u_i-N)\times v\|^2=(S_i-S_0)^2+S_iS_0\|n_i-n_0\|^2
$$
gives $\|n_i-n_0\|\le41s$.

Let $x_i$ be the intersection of the $i$th cap line with the horizontal plane through the origin. Its distance from the unit foot along the line is at most $s$. Thus $1\le\|x_i\|\le\sqrt{1+s^2}\le1+s^2/2$. The points $x_i$ have mutual distances at least $d$. Their radial projections $y_i$ to the unit circle have mutual chord distances at least $d-s^2$. Each cyclic azimuth gap is at least $\pi/4-2s^2$ because reducing an arc from $\pi/4$ by $2s^2$ reduces its chord by at least $2s^2\cos(\pi/8)>s^2$.

Start the cyclic order just after its largest gap, which is at least $2\pi/5$. Rotate the five $y_i$ forward in order by $0,2s^2,4s^2,6s^2,8s^2$. The first four gaps gain $2s^2$. The last retains more than $\pi/4$. The resulting feet $y'_i$ have all circle gaps at least $\pi/4$ and satisfy $\|x_i-y'_i\|<9s^2$.

For each of the four outsider feet $p$, clearance to the actual $i$th line gives $|(x_i-p)\cdot n_i|\ge d$. The same outsider has projected clearance to the new vertical line at $y'_i$ of at least
$$
 |(y'_i-p)\cdot n_0|\ge d-9s^2-(2+s^2/2)41s>153/200 .
$$
The four outsiders retain their mutual clearances.

The [five-parallel proof](../../classification/geometry/five.md) now applies with the circle gaps at least $\pi/4$ and with all tests on outsiders made at $r=153/200$. To check the clearance substitution, its single-arc case uses $y\ge r+\sin|a|$ and $1-r<\sin(0.241)$. Its split-arc case uses $r-\cos(\pi/4)>0.057$, $\cos(\pi/8)-r<0.160$, and $2r-\cos(\pi/8)>\cos(0.785+0.143)$. The remaining numerical comparisons and the integer verifier already enclose these domains at $r$. Its two compatibility graphs have no four-clique. The four outsiders therefore cannot coexist.

Run **python3 five_cap.py** for the rational bounds and both graph computations. The replay needs a C++17 compiler and GMP.
