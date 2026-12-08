# Two obstructions for contacts at supported turning vertices

Let a packing of pairwise nonparallel lines tangent to the unit sphere have clearance $R\in[153/200,79/100]$. In a positive equilibrium support, a **turning vertex** has degree two and the two incident common normals are independent. Mark a pair of axes $A,B$ if they contact each other at $R$ and are the two supported neighbors of a turning vertex $C$. Then the graph of marked pairs is **triangle-free and has maximum degree two**. The two endpoints of any marked pair also satisfy
$$
   |u_A\cdot u_B|>0.85,\qquad p_A\cdot p_B<0.06 .
$$
The radius interval includes every nine-axis maximizer with clearance at least the eight-ring threshold by the [nine-axis upper bound](../rotation-kernel/proof.md).

In particular a triangle whose three edges each carry their own turning degree-two neighbor (the six-vertex 3-sun) is an impossible supported pattern. Three distinct marked pairs with one common endpoint are also impossible. Additional contacts are allowed. The degree-two hypotheses refer to the positive support. A mandatory-contact mask can also admit a different support. For example, these two new forbidden patterns alone remove none of the 732 earlier minimal unmarked masks considered as exact graphs.

## One marked edge has a two-angle parameterization

Fix the turning line $C=e_1+\mathbb R e_3$. Its two closest points to its parents are both its foot $e_1$ by [axial moment balance](../../classification/contact_graphs/affine_equilibrium.md). The closest point on one parent is therefore $q=e_1+Rn$, for a horizontal unit vector $n=(k,y,0)$. Orient the parent direction as $u=\alpha(-y,k,0)+\beta e_3$, with $\alpha\ge0$ and $\alpha^2+\beta^2=1$. Its foot is $p=q-(q\cdot u)u=q+\alpha y u$. Tangency to the unit sphere gives $\alpha^2(1-k^2)=R^2+2Rk$, and the unique root in $[-1,1]$ is
$$
 k=\frac{\alpha^2-R^2}{R+\sqrt{R^2+\alpha^2(\alpha^2-R^2)}} .
$$
Indeed the quadratic has opposite signs at $-1$ and $1$ and the formula also covers $\alpha=0$. Its root lies in $[-R/2,1-R]$, so $y$ is nonzero. At the turning line positively weighted normal forces balance to a multiple of $e_1$. Thus the two parents have opposite signs of $y$. Reflections fixing the reference line and its foot let us impose $y_A>0$ and $\beta_A\ge0$, leaving both signs of $\beta_B$.

Write $x\in[0,1]$ for the tangent half-angle of $\arcsin\alpha$, so $\alpha=2x/(1+x^2)$ and $|\beta|=(1-x^2)/(1+x^2)$. For given $R$, two such parameters and the sign of $\beta_B$ cover every marked pair. With $N=u_A\times u_B$, the additional $A,B$ contact requires
$$
 ((n_A-n_B)\cdot N)^2=\|N\|^2.
$$
The checker retains this closed equality even at parallel boundary cells. Express $B$ and $C$ in the orthonormal frame $(p_A,u_A\times p_A,u_A)$. The remaining stabilizer of this unoriented reference line in $O(3)$ consists of the four matrices $\operatorname{diag}(1,\pm1,\pm1)$.

## Interval proof

The C++17 verifier covers the clearance interval with 32 closed bands. For each band, a $256\times256$ subdivision and both signs give a superset of the possible marked pairs by testing the displayed equality. Every surviving cell verifies the two endpoint inequalities above. Its interval vector
$$
  (p_A\cdot p_B,\ |u_A\cdot u_B|,\ |u_A\cdot p_B|,\ |p_A\cdot u_B|)
$$
marks every intersecting bin in a four-dimensional table.

For the triangle, construct independently two marked pairs at a common anchor, with every relative stabilizer choice. The other anchors must contact each other and have invariants occurring in the table. All required pairs from the two triples must remain separated. In particular the two turning axes are distinct. For the degree bound construct three such pairs and use all inter-pair clearances. The two neighbors of each turning vertex uniquely determine its marked pair in the positive support, so distinct marked pairs have distinct centers of turning. A turning vertex cannot itself be a supported neighbor of another turning vertex by the [degree-two independence lemma](../../classification/contact_graphs/stress.md). Thus all the cross-clearance tests apply.

Start with 20 subdivisions per half-angle in the triangle calculation and 40 in the degree calculation. For the latter, build a compatibility graph of the cells including all four reference stabilizers. A cell is incompatible with itself, checked explicitly. Every surviving triple of cells is a clique. Apply a common stabilizer transformation to give the member with smallest underlying cell index stabilizer index zero, which covers the ordering used by the verifier. Recursively bisect the widest angle interval of any surviving candidate. Discard a box only if a required equality, pairwise clearance or table membership is impossible. All initial boxes and all children are closed. Every division rounds outward on the fixed lattice $2^{-25}\mathbb Z$. Integer square roots are checked by integer comparisons and the reference tests avoid a division by any small cross-product norm.

Run with assertions enabled. With one zero-based argument between 0 and 31 the binary checks only that band.

```sh
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all marked_pairs.cpp -o /tmp/cylinder-marked-pairs
/tmp/cylinder-marked-pairs
```

The triangle replay exhausted 9,360,973 boxes at maximum depth 12, and the common-endpoint replay exhausted 22,468 boxes at maximum depth 2. Both counts include all 32 clearance bands and had zero unresolved boxes.
