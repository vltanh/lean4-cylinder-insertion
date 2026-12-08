## Nonuniform twists of a parallel group

Suppose an original configuration has clearance strictly greater than a chosen threshold $q>0$. Coorient a parallel group along $u$ and prescribe a nonzero leading slope $a_i$ for each foot. Set $V_i(t)=u+t a_i(p_i\times u)$. If $c=p_i\cdot p_j$ and $a_i+a_j\ne0$, direct expansion gives
$$
(p_i-p_j)\cdot(V_i(t)\times V_j(t))=-t(1-c)(a_i+a_j),\qquad
\lim_{t\downarrow0} d_{ij}(t)
=(1-c)\frac{|a_i+a_j|}{\sqrt{a_i^2+a_j^2-2c a_i a_j}} .
$$
Indeed the linear term of the cross product is $a_jp_j-a_ip_i$. The quadratic term is parallel to $u$ and is perpendicular to $p_i-p_j$. At distinct feet the denominator is nonzero under the displayed assumption.

**Two-block criterion.** Partition the group into two blocks and require positive leading slopes on one and negative leading slopes on the other. There are such slopes with all pair sums nonzero and all limiting distances strictly greater than $q$ if and only if every cross-block chord has squared length strictly greater than $2q$. Equivalently, each block must be a union of connected components of the graph joining pairs with $|p_i-p_j|^2\le 2q$.

For opposite slopes $a,b$, the identity $(a+b)^2-(a^2+b^2-2cab)=2ab(1+c)\le0$ bounds the limiting distance by $1-c=|p_i-p_j|^2/2$. Conversely, use slope $R>1$ throughout the positive block and $-1$ throughout the negative block. Equal-slope pairs converge to their full chords. The cross-block distances converge, as $R\to\infty$, to $1-c$. A single finite integer $R$ suffices for every mixed pair. To make the negative block dominant while retaining its polarity, use $+1$ and $-R$ instead. With that $R$ fixed, choose $t>0$ sufficiently small, then make the directions generic as above. Strict clearance and every acquired pair sign persist. This construction preserves the relaxed clearance, while some individual distances may have a smaller limit than their original value.

For four parallel lines with feet at the vertices of an inscribed square, give two adjacent feet slope $-1$ and the other two slope $5$. Up to a global sign the pair signs are positive except for the edge joining the two subordinate feet. Within each block the limiting distance is $\sqrt2$. Opposite vertices have limiting distance $2$, and mixed adjacent vertices have limiting distance $4/\sqrt{26}>153/200$, since $16\cdot200^2>26\cdot153^2$. Triangles containing the exceptional edge have the opposite sign product from the other triangles. Thus the internal signs cannot be made uniform by reorienting the lines.


More generally, order the connected components of the short-chord graph arbitrarily and give every vertex in component $k$ the same slope $e_k R^k$, for distinct integer ranks $k$ and signs $e_k$. Within a component the limiting distance equals the chord. Between components it tends, as $R$ grows, to half the squared chord, strictly above $q$ by definition. For sufficiently large finite $R$, the larger-ranked component determines the sign of the slope sum on every cross-component edge. Finitely many strict inequalities then persist under a sufficiently small fixed-feet generic perturbation.

The [full sign criterion](sign-completions.md) decides which prescribed edge patterns admit fixed-foot perturbations at a strict relaxation.
