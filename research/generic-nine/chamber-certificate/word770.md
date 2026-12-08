# A realizable order in class 770 that passes the archived angular test

The negative determinant word $18002308493457950192932876$ in class 770 has a physical realization of clearance greater than $3/25$. The same word and pair-sign mask admit a rational solution of the nine-axis bearing inequalities used by the archived angular test at $153/200$. The coordinates certifying the physical lower bound and the angular assignment are given separately.

The integer vectors $U_i,F_i$ in [word770.json](word770.json) give directions $u_i=U_i/|U_i|$ and feet $p_i=F_i/|F_i|$. We have $U_i\cdot F_i=0$. For each pair let $S_{ij}$ be its prescribed sign and $N=S_{ij}(U_i\times U_j)$. The verifier bounds square roots by adjacent multiples of $10^{-8}$ and checks
$$
\frac{F_i\cdot N}{|F_i|}-\frac{F_j\cdot N}{|F_j|}>\frac{3}{25}|N|.
$$
All 84 determinants are nonzero and their signs give the specified word, in increasing three-element subset-mask order.

The separate rational bearing assignment $g_{ij}$ is stored in hundredths of a degree. At vertex $i$ the entry for $j$ is listed in increasing order of $j$, omitting $i$. It specifies the bearing of the signed tangent toward $j$ relative to the chosen foot moment. The unsigned-direction tangent therefore has bearing $g_{ij}+180^\circ[S_{ij}<0]$. Its directed difference to the tangent toward $k$, reduced modulo $360^\circ$, lies in $(0,180^\circ)$ precisely when $\det(U_i,U_j,U_k)>0$. The smaller circular difference is the simulated spherical angle at $i$. In each triple the three angles sum to more than $180^\circ$, and the sum of each two minus the third is less than $180^\circ$. For every pair, $x=|g_{ij}|$ and $y=|g_{ji}|$ satisfy all nine archived linear cosine supports. This angular assignment leaves physical feasibility at $153/200$ unresolved.

Run `python3 check_word770.py` in this directory. The verifier uses integer and rational arithmetic and the Python standard library.
