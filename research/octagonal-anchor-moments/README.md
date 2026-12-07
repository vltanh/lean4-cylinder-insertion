# The octagonal parallel contact and two-point rotation bounds

Fix two parallel axes with common direction along the positive $z$-axis and feet obtained by rotating $e_y$ through $+\pi/8$ and $-\pi/8$. Their separation is exactly the eight-ring threshold $d=\sqrt{2-\sqrt2}$. The certificate gives a probability distribution on pairs of outside axes. Each sampled pair realizes four tangent lines with the specified anchors. All five distances involving an outsider strictly exceed $d$.

The distribution passes the stationary two-point rotation moment inequalities for **seven outsiders through harmonic degree twelve**. Proving that these two anchors admit at most six outsiders requires conditions beyond this family of inequalities. The distribution describes pairs. Simultaneous placement of seven outsiders remains open.

## The moment condition

Represent an outsider by a rotation $X$ carrying the reference foot and direction $(e_y,e_z)$ to its frame. For any degree $l$, write $D=D_l$ for the unitary rotation representation. A genuine seven-outsider placement gives marginal moments $M=\mathbb E D(X)$ and $P=\mathbb E D(X^{-1}Y)$ by sampling one uniformly random ordered pair of distinct outsiders. Sample after randomizing the allowed frame symmetries. The Gram matrix of the identity frame and the sum of the seven outsider features has expectation

$$
B_l=\begin{pmatrix}I&7M\\7M^*&7I+42P\end{pmatrix}\succeq 0.
$$

The Gram blocks on label vectors whose seven coefficients sum to zero are $I-P$, which is positive semidefinite because $P$ is an average of symmetrized unitary matrices. Both anchor frames have fixed rotations and are recovered by fixed matrix multiplication from the identity reference in the first block. Thus $B_l$ includes arbitrary stationary degree-$l$ Fourier coefficients for anchor–outsider and outsider–outsider interactions. Averaging over permutations accounts for arbitrary label weights on the seven interchangeable outsiders.

An independent reversal of an outsider direction right-multiplies its frame by $H=R_y(\pi)$. The corresponding fixed subspace $E$ contains the real cosine modes in even degree and the real sine modes in odd degree. Left multiplication by $H$ exchanges the two anchors. Averaging therefore projects both indices of $M$ to $E$. A simultaneous inversion of all feet followed by a global rotation $Z=R_z(\pi)$ fixes both anchors, sending $X$ to $ZXZ$. This splits the surviving block into even and odd azimuthal orders. The omitted blocks have identity diagonals (scaled by seven in the bottom block) and zero off-diagonals.

## Exact checks

The input uses integer homogeneous quaternions in the order $(w,x,y,z)$. For an outsider with rotation matrix $g$, its squared distance to the anchor at $\theta=\pm\pi/8$ is

$$
\frac{(g_{13}\cos\theta+g_{23}\sin\theta+g_{31})^2}
     {g_{13}^2+g_{23}^2}.
$$

The verifier encloses the square roots in the two anchor angles by rational intervals, then checks the exact quaternion distance between the outsiders. It computes harmonic matrices using the existing real Wigner binomial recurrence. The anchor–outsider block needs the unsymmetrized rotation coefficient. The outsider–outsider block averages both orders of the pair.

In the rational harmonic normalization the identity has diagonal $G_{mm}=b_m/\lfloor\sqrt{b_m}\rfloor^2$, where $b_m=(2-\mathbf 1_{m=0})\binom{2l}{l+m}$. The check subtracts $10^{-5}\operatorname{diag}(G,7G)$ before testing each block. Each rotation coefficient is rounded down to a multiple of $10^{-16}$. The absolute error in any averaged block entry is at most $42\cdot10^{-16}$. Subtracting that quantity times the block dimension from each diagonal covers the rounding error in operator norm. Exact rational symmetric elimination then verifies positive definiteness.

Run the verification with Python 3 from this directory.

~~~sh
python3 verify.py
~~~

The checker uses Python's standard library and the neighboring foot-distance-kernel Wigner recurrence.
