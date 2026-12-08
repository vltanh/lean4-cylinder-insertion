# Certified regions for the tetrahedron with one turning subdivision

Use the five axes and signs of [the four-hub reduction](four_hubs.md). Each axis is represented by its unit foot and direction. The parent half-angle parameters $a,b$ lie in $[0,1]$, and the sign of the second parent's vertical component remains free.

## A parent-clearance atlas

The atlas partitions each half-angle into 64 equal subintervals and $[0.765,0.790]$ into 16 equal radius bands. The tested endpoints are rounded outwards. Let $n_A,n_B$ be the unit normals from the foot of $F$ to its closest points on the two parents. Put $N=u_A\times u_B$. The displacement between those points is $R(n_A-n_B)$. Thus every pair of distinct directions with clearance at least $R$ satisfies $((n_A-n_B)\cdot N)^2\geq |N|^2$. The verifier checks this and the usual point-to-line upper bounds. Every rejected box excludes all remaining axes and every bearing branch.

| Sign of $\beta_B$ | Parent squares excluded for every radius | Individual radius slabs excluded |
|---|---:|---:|
| $+$ | 78 / 4,096 | 1,410 / 65,536 |
| $-$ | 462 / 4,096 | 7,942 / 65,536 |

`--list-parent-survivors` prints every box still open after this test, in the form `open,sign,i,j,k`. The closed parameter rectangle has $a\in[i/64,(i+1)/64]$, $b\in[j/64,(j+1)/64]$, and radius band $k$ of 16. Neighboring boxes overlap at their endpoints. This is an exact specification of the atlas complement.

The [global upper bound](../foot-distance-kernel/README.md#an-unrestricted-nine-axis-upper-bound) excludes every radius $R\ge0.785$. Discard lines in the survivor list with $k\ge13$, since $R\ge153/200+k/640$ there. This leaves 98,820 of the original 131,072 slabs. In 557 of the 8,192 parent squares every radius is excluded.

## A full fiber near the geometric control

Every positive trivalent equilibrium is excluded throughout the box

$$
  0.7653\le R\le0.7655,\quad
  0.9174\le a\le0.9195,\quad
  0.6903\le b\le0.6924,\quad\operatorname{sign}\beta_B=-.
$$

This includes the [rigorous geometric control](four_hubs.md). It quantifies over every possible $X,Y$. In the orthonormal frame $(p_A,u_A\times p_A,u_A)$ write the unit common normal to $AX$ as $n=(c,\pm\sqrt{1-c^2},0)$, put $m=(-n_y,c,0)$ and $t=R+c$. Every child touching $A$ has the form

$$ p_X=t n+\sqrt{1-t^2}(v m+w e_3),\qquad u_X=v e_3-wm,\qquad v^2+w^2=1. $$

Indeed $p_X\cdot n=t$, and the direction is orthogonal to both the foot and the common normal. At $|t|=1$ any bearing is retained. The code covers $c\in[-1,1-R]$ by setting $c=-1+(2-R)z^2/(z^2+(1-z)^2)$, $0\le z\le1$. Four signed quadrants of the rational half-angle chart cover $(v,w)$. The contact with $B$ and clearance from $F$ are direct interval predicates. This searches both child bearings exhaustively, including any quartic multiple root.

For each surviving pair, test $XY$ contact and the four hub determinants. At $A$, the three torques include a multiple of $u_F$. The other two torques must have oppositely directed projections on $u_F^\perp$, unless both projections vanish. Write $S_{AX}=(p_A-p_X)\cdot(u_A\times u_X)$. The outward torque on $A$ is a positive multiple of $S_{AX}T_{AX}$, where $T$ is the [polynomial torque](trivalent_wings.md). A positive lower bound on

$$ S_{AX}S_{AY}\big(T_{AX}\cdot T_{AY}-(T_{AX}\cdot u_F)(T_{AY}\cdot u_F)\big) $$

therefore rejects the pair. The same test applies at $B$. The four determinant tests are repeated with the [near-parallel torque enclosures](trivalent_wings.md). Positive powers-of-two rescalings preserve these tests. Pairing every initial child cell with itself and all subsequent cells covers all unordered pairs; failed tests trigger subdivision of a widest child parameter. Run

```sh
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all four_hub_fibers.cpp -o four_hub_fibers
./four_hub_fibers
./four_hub_fibers --list-parent-survivors
```

The cold replay retained 239 initial child cells and processed 366,159 pair boxes, reaching depth 16 with zero unresolved.

## Singular limits and the remaining scope

The five-line relaxation alone admits the following limiting input at $R=\sqrt{2-\sqrt2}$. Write $s=\sqrt{1-R^2}$, $c=s-R$, $t=\sqrt{1-c^2}$. Take $A,B,X,Y$ vertical through $(s,\pm R)$ and $(c,\pm t)$, respectively. Take $p_F=(s,0,-R)$ and $u_F=(R,0,s)$. Then $FA=FB=R$ and $FX=FY=t>R$. Every vertical pair has separation at least $R$. In the turning chart $a=b=R/(1+s)$ and $\beta_B<0$. The two normals at $F$ have become opposite in this limit.

The skew contact polynomials vanish on each vertical pair. For each cross pair in $\{A,B\}\times\{X,Y\}$ the horizontal $x$-offset equals $R$. The stable normalized horizontal direction along $e_2$ is therefore among its permitted branches. Its stable torque is parallel to $e_2$, making both $A,B$ determinants vanish. At $X,Y$ the two incoming torques are already collinear. The signed projections computed from the skew polynomials also vanish. Hence a local interval proof using just these equations has a nonempty relaxed zero set, even though this input is neither an all-skew solution nor a genuine turning equilibrium. The global four-direction cap excludes this configuration and a small neighborhood in any nine-axis packing. Combining that cap with a global interval subdivision has not been certified. The 69 exclusive contact graphs remain open outside the certified regions.
