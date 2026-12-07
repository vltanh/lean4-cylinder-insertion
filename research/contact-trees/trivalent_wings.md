# Excluding a five-axis positive support and 146 exact contact graphs

Assume $R\in[153/200,79/100]$ and distinct direction classes. Let $A,B,D$ be three mutually contacting axes. Suppose $A,B$ have a turning degree-two supported neighbor $C$ and $A,D$ have another, $E$. If the only supported neighbors of $B$ are $A,D,C$, and the only supported neighbors of $D$ are $A,B,E$, the pattern is impossible. Additional contacts of zero weight do not affect the statement. This rules out a complete five-axis positive support in the nine-axis problem.

The [marked-pair construction](marked_pairs.md) gives all placements of $(A,B,C)$ and $(A,D,E)$ with the first line fixed, using four interval angle parameters and the common clearance. In addition to the displayed contacts, $C,E$ must be separated from each other and each other's parent. The new conditions are torque equilibrium at $B,D$.

## Two planes of edge torques

Write $P_i$ and $u_i$ for unit feet and directions, and $q_i$ for a closest point on axis $i$ at a contact $ij$. Either endpoint has the same torque direction $q_i\times (u_i\times u_j)$. At $C$ both closest points are its unit foot, so the edge torque at $B$ from $C$ is parallel to $u_C$. At $D$ the edge from $E$ likewise has torque parallel to $u_E$. Since the two outer anchors are trivalent in the positive support, their balances require
$$
   \det(T_{AB},u_C,T_{BD})=0,\qquad
   \det(T_{AD},u_E,T_{BD})=0.
$$
These equations allow either orientation of each torque. Each determinant is necessary even without requiring the signs of its coefficients.

For a pair of axes with parameters $p,u$ and $q,v$, define $k=u\cdot v$, $a=p\cdot v$, $b=q\cdot u$. One polynomial representative is $T=u(a+kb)-v(b+ka)$. Indeed the axial parameter on the first line is $(b+ka)/(1-k^2)$, obtained by projecting the two closest endpoints onto both directions. Substitution gives the displayed vector after multiplying the cross product torque by $1-k^2$.

## Reconstructing the common normal near parallel directions

Use local coordinates $(p,u\times p,u)$ of the first line. Write the other foot as $(X,Y,Z)$ and its unit direction as $(L,J,k)$. Put $d=(X-1,Y)$, $\rho=\sqrt{L^2+J^2}$. Distinct directions give $\rho>0$. The horizontal unit direction $e=(L,J)/\rho$ has perpendicular $(-e_y,e_x)$. Contact forces the projection of $d$ onto this perpendicular to be $\pm R$. Thus $D=\|d\|^2\ge R^2$ and there are at most four signed candidates
$$
   e=\frac{\pm\sqrt{D-R^2}\,d\ \pm R(d_y,-d_x)}{D}.
$$
Retain only intervals in $[-1,1]^2$ consistent with $\rho e=(L,J)$. For $k\ne0$ a second polynomial-and-radical representative of the physical torque, up to a nonzero factor, is
$$
  \big((e_x X+e_y Y-k^2 e_x)e_x,\ (e_x X+e_y Y-k^2 e_x)e_y,\ k L\big).
$$
To check this, cross $(1,0,t)$ with $(-J,L,0)$ and multiply by $k$, where $t=(Z+kL)/\rho^2$. Orthogonality $LX+JY+kZ=0$ gives the formula. The verifier uses this second representation only when it can certify $|k|\ge1/2$ and $D\ge1/4$. In other boxes the direct torque representative suffices. The reconstruction has no division by $\rho$ and remains a safe outer enclosure approaching parallel boundaries.

A configuration satisfying both determinants must have consistent candidates for all three edges, particularly the shared $BD$ edge. The interval replayer compares both determinants with the same $BD$ candidate. It covers all 32 radius bands and all four relative symmetries of the two marked pairs.

## Impact on the graph enumeration

The existing catalog contains 732 spanning contact graphs for a maximizing all-distinct representative. When each graph is considered as the full contact graph, the previous support tests admit 2,018 assignments. The new obstructions exclude 213 assignments, eliminating all admissible supports on **146 exact graphs**. The 586 remaining masks still admit at least one assignment. A proper supergraph may support different edges. The strengthened census therefore follows every failed mask through its possible edge extensions before removing redundant supersets. Regeneration yields exactly the 586 remaining masks as a complete spanning cover, with 146, 393, 46 and 1 graphs at 12, 13, 14 and 15 contacts respectively. No replacement mask is needed.

`wing_graphs.py` reuses the existing ear and positive-support generator, adding the new exclusions after its original tests. It separately counts all previously permitted assignments on the old exact masks. Its optional audit file gives one row per exact mask. The following commands run from this directory.

```sh
c++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=all trivalent_wings.cpp -o /tmp/cylinder-trivalent-wings
/tmp/cylinder-trivalent-wings
python3 wing_graphs.py --direct-only --audit /tmp/cylinder-wing-assignments.csv --write-cover /tmp/cylinder-direct-wing-cover.csv
```

The metric replay exhausted 25,727,713 boxes with maximum depth 15 and zero unresolved boxes. The graph enumeration counts complete positive-support assignments and exact contact graphs. The continuous feasibility of the surviving cases remains open.

The [complete three-hub exclusion](three_hubs.md) also treats both possibilities for a degree-two connection from $B$ to $D$. It gives the stronger graph census archived in `wing_cover.csv`.
