# A multiscale strengthening

Use the tangent-line family, alphabet and constants from the [one-scale construction](README.md). Put $g(h)=f(h)-ch$, and use reduced coordinates $x=\lambda,\ y=\tau-\pi/2-c\lambda$. In a fixed neighborhood of the origin the distance of any two axes is at least
$$
 C_0\left|\Delta y-g(\Delta x)\right|.
$$
The two properties of the phase needed below are
$$
 |g(x)-b x^3|\le C |x|^7,\qquad |g'(x)|\le 4b |x|^2
$$
for sufficiently small $|x|$. The derivative estimate follows directly from the analytic expansion $g'(x)=3b x^2+O(x^6)$.

**Theorem.** For every positive integer $L$, there exists $A_L>0$ such that for all sufficiently large $n$,
$$
 R_n\ge A_L n^{-q_L},\quad
 q_L=\frac{21}{21+4\beta\sum_{t=0}^{L-1}5^{-t}},\qquad
 \beta=\frac{\log14}{\log91}.
$$
In particular three levels give $q_3=0.8785940029\ldots<22/25$, so $R_n\gg n^{-22/25}$. More generally every exponent strictly larger than
$$
 q_*=\frac{21}{21+5\beta}=0.8777346299\ldots
$$
is achieved. The implicit constant can depend on the chosen exponent.

**Proof.** Fix $L$, a positive integer $k$, and let $k_0=0,\ k_1=k,\ k_{l+1}=5k_l+1$ for $1\le l<L$. At level $l$ put
$$
 u_l=\kappa Q^{-7k_l},\quad
 H_l=Q^{4k_l},\quad
 X_l=H_lu_l=\kappa Q^{-3k_l},\quad
 \gamma_l=bu_l^3,
$$
with the same small $\kappa$ as in the one-scale construction.
Independently choose each horizontal index $0\le i_l<H_l$. Choose the nonnegative integer $j_l<Q^{21(k_l-k_{l-1})-1}$ by restricting positions $0,3,\ldots,12k_l-3$ of its base-$Q$ expansion to $B$, as before. The inequality $21(k_l-k_{l-1})-1\ge12k_l$ leaves enough digit positions at every level. At level one this is immediate, and subsequently it follows from $k_l\ge 5k_{l-1}$.

Use the axis given by the sums
$$
 x=\sum_{l=1}^L i_lu_l,\qquad y=\sum_{l=1}^L \gamma_l j_l.
$$
The horizontal sum is at most $2X_1$ and the vertical sum at most $2b\kappa^3/Q$, placing all parameters in the fixed angular neighborhood uniformly in $k,L$. Indeed the vertical range at each level $l$ is at most $b\kappa^3Q^{-21k_{l-1}}/Q$, and successive nontrivial ranges decrease by a factor at least $Q^{21}$.

Consider two distinct index sequences and let $l$ be the first index where their pairs differ. Write $h=(i_l'-i_l)u_l$, $v=(j_l'-j_l)\gamma_l$. The single-level digit and Taylor argument gives
$$
 |v-g(h)|\ge 3\gamma_l/4 .
$$
Write $\xi,\zeta$ for the remaining signed differences in the horizontal and vertical sums. If $l<L$, the two geometric tails give
$$
 |\xi|\le 2X_{l+1},\qquad |\zeta|\le 2\gamma_l/Q.
$$
If $l=L$ the tails are zero. In the first case $|h|+|\xi|\le2X_l$, and hence
$$
 |g(h+\xi)-g(h)|
 \le 4b(2X_l)^2 (2X_{l+1})
 =32 bX_l^2X_{l+1}
 =32\gamma_l/Q^3.
$$
Here the last equality uses $k_{l+1}=5k_l+1$. Since $2/Q+32/Q^3<1/4$, the total signed discrepancy satisfies
$$
 |v+\zeta-g(h+\xi)|\ge\gamma_l/2\ge\gamma_L/2 .
$$
This proves injectivity of the parametrization and gives clearance at least $C_0\gamma_L/2$ uniformly over all pairs, including pairs with equal longitude.

At level $l$, the number of pairs is exactly
$$
 Q^{4k_l}\,14^{4k_l}\,Q^{21(k_l-k_{l-1})-1-4k_l}
 =14^{4k_l}Q^{21(k_l-k_{l-1})-1}.
$$
Thus the total is
$$
 N(k,L)=Q^{21k_L-L}14^{4\sum_{l=1}^L k_l}.
$$
For fixed $L$, $k_l=5^{l-1}k+(5^{l-1}-1)/4$. Substitution gives $\sum_{l=1}^L k_l=k_L\sum_{t=0}^{L-1}5^{-t}+O_L(1)$, and
$$
 N(k,L)\asymp_L(Q^{21k_L})^{1/q_L}.
$$
The ratio $N(k+1,L)/N(k,L)$ is a fixed positive constant depending on $L$ alone. Consequently every sufficiently large $n$ lies between consecutive counts comparable to $n$. Retaining $n$ axes from the larger packing yields clearance at least a constant depending on $L$ times $n^{-q_L}$. The dilation argument transfers this to cylinders. Finally $q_L\downarrow q_*$. For a given $q>q_*$, fix $L$ with $q_L<q$ before applying the all-$n$ estimate.

For an exact check of the three-level exponent use $14^{12}>91^7$ and $1+1/5+1/25=31/25$. Substitution gives $q_3<1575/1792<22/25$.

## An endpoint estimate for every large cardinality

There exist absolute constants $A>0$ and $N$ such that, for $n\ge N$,
$$
 R_n\ge A\,n^{-q_*}(\log n)^{-q_*D},\qquad
 D=\frac{\log(Q\cdot14^5)}{\log5}.
$$
The logarithmic loss at the endpoint is explicit. In particular this single bound implies every fixed-exponent estimate with $q>q_*$.

To obtain every final scale $m\ge1$, start with $m$ and repeatedly replace $a>5$ by $\lfloor(a-1)/5\rfloor$. Read the resulting sequence in increasing order as $k_1,\ldots,k_L=m$. Then $1\le k_1\le5$ and
$$
 k_{l+1}=5k_l+e_l,\qquad 1\le e_l\le5.
$$
The digit capacities and vertical tail bounds above apply verbatim. The horizontal tail satisfies $32 b X_l^2 X_{l+1}=32\gamma_l Q^{-3e_l}\le32\gamma_l/Q^3$. Thus the same positive constant times $Q^{-21m}$ bounds the clearance below, uniformly in $m,L$.

The identity $4\sum_l k_l=5m-k_1-\sum_l e_l$ and $L\le1+\log_5m$ give the exact count and its lower bound
$$
 Q^{21m-L}14^{5m-k_1-\sum_l e_l}
 \ \ge\frac{(Q^{21}14^5)^m}{(Q14^5)^L}
 \ \ge\frac{(Q^{21}14^5)^m}{(Q14^5)m^D}.
$$
Write $A_0=Q^{21}14^5$, $B_0=Q^{21}$, and $T(m)=A_0^m/((Q14^5)m^D)$. Take the first sufficiently large $m$ with $T(m)\ge n$. The ratio $T(m)/T(m-1)\le A_0$ gives $A_0^m\le (Q14^5) A_0 n m^D$. Also $m=O(\log n)$, since $T(m)\ge A_0^{m/2}$ eventually. Select any $n$ axes. Their clearance is at least a constant times $B_0^{-m}=(A_0^m)^{-q_*}$, which proves the claim after dilation. This argument retains a logarithmic loss at $q_*$.
