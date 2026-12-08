# An exact eight-cylinder lower bound

Let $R_8$ be the largest common radius of eight solid circular cylinders of infinite length with disjoint interiors, each tangent to the unit ball. Then
$$
   0.70667445568 < R_8 < \frac{14558721}{18995711}.
$$
The right inequality is due to Matić, Radoičić and Spomer. Table 1 of Glazyrin lists 0.67149 as its lower bound for eight cylinders, obtained by evaluating an Ogievetsky–Shlosman family. The rational packing gives the stronger lower bound. Eight-ring insertion concerns nine cylinders. [Matić–Radoičić–Spomer, §§10, 13](https://arxiv.org/html/2610.13972v2) · [Glazyrin, Table 1](https://arxiv.org/html/2611.00251v1)

## Construction

For $q=(a,b,c,d)\ne 0$ write $s=a^2+b^2+c^2+d^2$. The first two columns of the corresponding rotation matrix give a unit tangency point and a unit tangent direction
$$
 p=s^{-1}(a^2+b^2-c^2-d^2,\ 2(bc+ad),\ 2(bd-ac)),\qquad
 v=s^{-1}(2(bc-ad),\ a^2-b^2+c^2-d^2,\ 2(cd+ab)).
$$
Use the two integer quaternions
$$
 q_A=(100000000,50745414,-49193607,24963500),\qquad
 q_B=(18228305,-23605213,-5534999,100000000).
$$
Let $T(x,y,z)=(-y,x,-z)$. Take the four images of each line $p+\mathbb R v$ under the powers $T^k$, $0\le k<4$. Both orbits are exact. A numerical search supplied the seeds. The proof uses only the rational coordinates displayed here.

## Exact distance calculation

For each pair with feet $p_i,p_j$ and directions $v_i,v_j$, set $u=v_i\times v_j$. The squared distance is
$$
 \frac{((p_i-p_j)\cdot u)^2}{u\cdot u}.
$$
All 28 denominators are positive. Substitution yields the smallest squared distance
$$
 h=\frac{1731910770677473042661349089206266398653316829808045280648464}
 {2525387998787832435989857747096567258728825326132658911202985}.
$$
It occurs between the second seed and its first image. With $r=70667445568/10^{11}$, cross multiplication gives $h>(2r/(1+r))^2$. Dilation by $1+\rho$ produces cylinders of radius $\rho=\sqrt h/(2-\sqrt h)>r$ tangent to the unit ball with disjoint interiors.

Run `python3 scripts/verify_eight.py` from the repository root to reproduce every rational comparison. The strict lower bound is proved in the normalized-axis packing model in Lean. The exact unrestricted optimum remains open. [EightWitness.lean](../../../CylinderPacking/EightWitness.lean)

## Exact optimum for coplanar directions

For each $n\ge3$, consider tangent axes whose direction vectors lie in a common two-dimensional linear subspace. The largest radius in this class is exactly
$$
  \omega_n=\frac{\sin(\pi/n)}{1-\sin(\pi/n)}.
$$
To see this, take the common direction plane horizontal and record each line's constant height. Rotate each class of mutually parallel lines rigidly about the vertical axis until all classes have the same horizontal direction. Within a class this preserves distances. Before rotation, two lines from different classes have horizontal projections meeting at a point, so their distance equals the absolute height difference. Rotation preserves both heights and the new distance is at least their difference. Thus straightening preserves tangency and can only increase pairwise distances. With all lines parallel their normalized feet lie on the unit circle. Some consecutive angular gap is at most $2\pi/n$, and the corresponding chord has length at most $2\sin(\pi/n)$. The regular ring attains equality.

This also classifies equality in the restricted problem. The straightened feet must form a regular polygon, since every consecutive angular gap must be at least $2\pi/n$. Whenever adjacent vertices belong to different original parallel classes, their chord must be vertical, as its length equals the minimum clearance while its vertical component is at least that clearance. An odd regular polygon has at most one vertical edge. A cyclic labelling cannot change class exactly once, so all original axes were parallel. For even $n$, if any change occurs, there are exactly two changes, on opposite edges. Each half-polygon then has a single class. Conversely, if two opposite edges are vertical, rotate the upper and lower halves independently about the vertical axis. Their two height sets are separated by at least the common side length, so every such choice attains equality.
