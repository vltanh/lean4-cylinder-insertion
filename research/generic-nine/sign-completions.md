# Which internal pair signs can a fixed-foot perturbation realize?

Fix a configuration of tangent lines with clearance $d>q>0$. Coorient one parallel group along the unit vector $u$. For its distinct feet $p_i$, prescribe the desired signs $S_{ij}$ of $(p_i-p_j)\cdot(V_i\times V_j)$. Each sufficiently nearby oriented direction at the same foot is represented, up to positive rescaling, by
$$
V_i=u+s_i(p_i\times u).
$$

**Fixed-foot sign criterion.** A prescribed completion occurs in arbitrarily small generic perturbations with every clearance strictly greater than $q$ if and only if, independently in each parallel group, there are nonzero real numbers $a_i$ satisfying
$$
S_{ij}=-\operatorname{sgn}(a_i+a_j),\qquad
(1-c_{ij})^2(a_i+a_j)^2
>q^2(a_i^2+a_j^2-2c_{ij}a_i a_j)
\quad(i<j),
$$
where $c_{ij}=p_i\cdot p_j$. Originally nonparallel pairs must keep their original signs. Individual pair distances within a split parallel group can change by a finite amount even in the limit.

To see necessity, put $c=c_{ij}$. The component of $V_i\times V_j$ in $u^\perp$ is $s_jp_j-s_ip_i$. Its component along $u$ is $s_i s_j\,[u\cdot(p_i\times p_j)]u$. The signed numerator is $-(1-c)(s_i+s_j)$, and the squared cross-product norm is
$$
s_i^2+s_j^2-2c s_i s_j+s_i^2s_j^2(1-c^2).
$$
The final term is nonnegative. The actual strict clearance therefore implies the stated quadratic inequality with $a_i=s_i$. If an individual slope is zero, change it by a sufficiently small amount. Genericity, the strict clearance and all specified signs are open at the perturbed configuration, so this removes every zero slope at once.

Conversely take $s_i=t a_i$, $t>0$. The strict quadratic inequality forces $a_i+a_j\ne0$. Its denominator $a_i^2+a_j^2-2c a_i a_j=|a_jp_j-a_ip_i|^2$ is positive: the only possible coincidence at distinct unit feet with nonzero slopes would be antipodal feet with $a_i+a_j=0$. The limiting pair distance is
$$
(1-c)\frac{|a_i+a_j|}{\sqrt{a_i^2+a_j^2-2c a_i a_j}}>q.
$$
The sign is exactly $S_{ij}$ for every $t>0$. For all sufficiently small $t$, every group and every cross-group pair thus satisfies the desired strict conditions. Make a further arbitrarily small fixed-foot perturbation using the determinant-polynomial argument of the approximation theorem. All acquired signs and strict inequalities persist. This proves attainability for the full configuration.

The [endpoint theorem](endpoint-completions.md#one-linear-test-at-a-strictly-smaller-clearance) also gives a single linear feasibility test for this strict version, and at most one fewer test than there are members of a group for the limiting version at equality.

## A finite difference-constraint test

Choose the polarities $e_i\in\{-1,1\}$ and put $x_i=\log |a_i|$. For each pair write
$$
A=(1-c)^2-q^2,\qquad B=(1-c)^2+q^2c .
$$
Here $B>0$. For $c\ge0$ this follows from $c<1$. For $c<0$ use $q^2<|p_i-p_j|^2=2(1-c)$, which gives $B>(1-c)(1+c)\ge0$. Dividing the quadratic inequality by $2|a_i a_j|$ gives
$$
A\cosh(x_i-x_j)+e_i e_j B>0.
$$

* If $e_i=e_j$, require $S_{ij}=-e_i$. For $A\ge0$ there is no further constraint. For $A<0$ impose $|x_i-x_j|<\operatorname{arcosh}(B/(-A))$, a pair of linear difference bounds. The argument exceeds one since equal slopes give the original chord, strictly larger than $q$.
* If $e_i=-e_j$, feasibility requires $A>0$. The sign $S_{ij}$ selects the endpoint $w$ with $e_w=-S_{ij}$, whose magnitude must dominate the other endpoint $v$. Impose $x_w-x_v>\operatorname{arcosh}(B/A)$. This is defined since $B-A=q^2(1+c)\ge0$. For antipodal feet the right-hand side is zero.

For each polarity assignment the constraints now have the form $x_j-x_i<h_{ij}$. Such a finite system is feasible exactly when every directed cycle has positive total bound. Summing the inequalities gives necessity. For sufficiency, decrease all bounds by the same small positive amount, chosen below the least mean bound of any simple directed cycle when a cycle exists. The resulting weak difference system has no negative cycle and admits shortest-path potentials after adjoining a source. These potentials satisfy the original strict inequalities. The search has at most $2^m$ polarity assignments for a group of $m$ feet. With algebraic input, even the cycle comparisons can be exact: $\exp(\operatorname{arcosh} r)=r+\sqrt{r^2-1}$, so the sign of a sum of these signed bounds is determined by comparing a product of positive algebraic numbers with one.

The [short-chord criterion and square example](nonuniform.md) give a geometric specialization when only the vertex polarities are prescribed.
