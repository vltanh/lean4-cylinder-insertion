# A forced pair of feet less than 60 degrees apart

Every nine-line packing at clearance $a=7653/10000$ has two tangency feet with dot product strictly greater than $1/2$. Choose the closest pair of feet. Their chord is strictly less than one, and the acute angle between the same two line directions is less than $41^\circ$. This includes parallel lines. The argument applies at the eight-ring threshold $d=\sqrt{2-\sqrt2}>a$.

## The rotation certificate

Use the repository’s [rotation kernels](../rotation-kernel/proof.md) with the reference foot along the $y$-axis and direction along the $z$-axis. In relative ZYZ Euler angles put $x=\cos\alpha$, $y=\cos\gamma$, $z=\cos\beta$. The foot dot product equals the rotation matrix’s $(2,2)$ entry, $xy-z\sin\alpha\sin\gamma$. A separated pair, including a parallel pair, has an Euler representation with $|x-y|\ge a$.

The certificate gives positive semidefinite Fourier blocks for a function $F$ on rotations. Write $T=F(I)$. Positive definiteness gives $\sum_{i,j}F(g_i^{-1}g_j)\ge0$. The checker establishes $F<-T/8$ throughout the closed pair domain
$$
 |x-y|\ge a,\qquad xy-z\sin\alpha\sin\gamma\le1/2 .
$$
If all pairs belonged to that domain the sum would be less than $9T-72T/8=0$.

Here are the symmetries and numerical details of the replay. Both the kernel polynomials $P,Q$ in $F=P+\sin\alpha\sin\gamma\,Q$ and the domain are symmetric in $x,y$. Flipping both cosine signs leaves them invariant because the two angular indices of each matrix entry have the same parity. Arrange $x\le y$ with $y\ge0$. For each cosine sign and sine-product sign, encode the two acute reference angles by $u,v\in[0,1]$ using their half-angle tangents. Then $\cos\theta=(1-u^2)/(1+u^2)$ and $\sin\theta=2u/(1+u^2)$. Multiply by positive denominators. The checker obtains rational tensor Bernstein coefficients on $[0,1]^2\times[-1,1]$. It rounds lower bounds down to multiples of $2^{-30}$ and subdivides closed intervals. A box closes if its kernel inequality is strict or if an assumed domain constraint is strictly violated. The four runs visit 517,248 boxes in total. No sampled optimizer output enters this check.

## The same pair has close directions

For a skew pair take a unit common normal $n$, signed so that $x=p\cdot n=m+h$ and $y=q\cdot n=m-h$ with $h\ge a/2$. Here $x,y$ are the two actual heights of the feet. Let $c=p\cdot q>1/2$. Neither foot can have height $\pm1$, since the other height would then have magnitude at least $c$ on the same side and the height difference would be below $1/2$. Put $s=m^2$. The absolute direction dot product is
$$
 \frac{c+h^2-s}{\sqrt{s^2-2(1+h^2)s+(1-h^2)^2}} .
$$
The numerator is positive: $|m|\le1-h$ gives $c+h^2-m^2\ge c-1+2h>0$. Differentiating with respect to $s$, the derivative has the sign of
$$
 (1-c)s+(1+h^2)(c+h^2)-(1-h^2)^2 .
$$
This is positive for $c\ge1/2$ and $h\ge a/2$, already at their lower endpoints. Thus the direction dot product in absolute value exceeds $(1/2+(a/2)^2)/(1-(a/2)^2)>757/1000>\cos(41^\circ)$. A parallel pair satisfies the same claim directly.

## A single quaternion chart for the second line

Fix the first line at the reference frame. Orient the second direction to make its dot product with the reference direction positive. In quaternion coordinates $(w,b,c,e)$, the two dot products imply $3(b^2+e^2)<w^2+c^2$ and $7(b^2+c^2)<w^2+e^2$, the latter using the weaker $3/4$ direction bound. In a unit quaternion, $b^2+e^2<1/4$ and $b^2+c^2<1/8$, so $w^2>5/8$. Normalize the dominant coordinate to $w=1$.

Reflections in the coordinate planes fixing the $y$-axis, applied to the whole arrangement, conjugate the relative rotation and realize each even sign change of $(b,c,e)$. Interchanging the two chosen lines gives the inverse relative rotation and negates all three coordinates. The resulting eight choices allow $b,c,e\ge0$. For a skew pair its squared clearance is
$$
 \frac{4b^2 e^2}{(b^2+c^2)(1+e^2)}.
$$
For the parallel boundary $b=c=0$ the squared clearance is $4e^2/(1+e^2)$. The dot-product inequalities first give $e^2<2/5$. The clearance formula and $d^2>4/7$ now give $c^2\le b^2$. Consequently $3e^2+2b^2<1$ and a second use of the clearance formula gives $c^2\le3b^2/4$. In particular $\tan(\pi/8)\le e<1/\sqrt3$.

The exact root-cell enumeration uses these inequalities and the full foot-chord and line-distance bounds. In the positive chart it leaves **13 closed cubes at side $1/8$**, **55 at $1/16$**, or **236 at $1/32$**. These cover only the relative pose of the second line. Seven other axes still have to be placed. For any chosen pose, every foot pair in the packing has dot product at most that of the two anchors, by the choice of closest feet.

Run from this directory with NumPy, SymPy and assertions enabled.

```sh
python3 check_foot_kernel.py sixty.json 1/2
python3 anchor_cells.py --depth 3 --list
```
