# Global bearing-sign exclusions at a trivalent parent

Use the [subdivided tetrahedron](four_hubs.md), with the turning line $F$, its parent $A$, and the two other supported neighbors $X,Y$ of $A$. All directions are distinct. In the child chart [used by the interval proof](four_hub_fibers.md), the two children have eight bearing octants each: two signs of $y$ and four quadrants of $(v,w)$. **Twelve of the 36 unordered octant pairs are impossible** for every parent angle, both signs on the other parent, and every clearance in the search band. A further normal interval gives an exclusion independent of the bearing's cosine.

## Physical torque in the first-parent chart

Use the oriented frame $(p_A,m_A,u_A)$ with $m_A=u_A\times p_A$. For a child let $n=(c,y,0)$ be the unit normal pointing from $A$ to the child, $m=(-y,c,0)$, $t=R+c$, $h=\sqrt{1-t^2}$, and $v^2+w^2=1$. Its foot and direction are

$$ P=t n+h(v m+w e_3),\qquad u=v e_3-wm. $$

The skew hypothesis gives $w\ne0$. The point of closest approach on $A$ is $(1,0,z)$ and the corresponding point on the child is $(1,0,z)+Rn$. Comparing the $m$ and $e_3$ coordinates with $P+\ell u$ yields

$$ \ell=(h v+y)/w,\qquad z=(h+v y)/w. $$

The outward unit force on $A$ is $-n$, hence its oriented torque is

$$ T=(zy,-zc,-y). $$

Multiplying by $|w|$ gives a bounded, sign-preserving formula even as the child approaches parallelism with $A$. In particular, the choice of bearing quadrant carries a physical torque sign that a polynomial multiplied by $|u_A\times u|^2$ can lose at the parallel boundary. [Exact rational replay](four_hub_signs.py)

In the original turning chart $F$ is vertical and $A$ has parameter $\alpha>0$, $\beta\ge0$ and normal $(k,y_A,0)$ with $y_A>0$. At the foot of $F$ the torque from $A$ is $-y_A u_F$. The opposite torque on $A$ therefore points along $u_F$, whose coordinates in the $A$ frame are

$$ U=(\alpha y_A\beta,-\alpha(R+k),\beta). $$

The bound $k\ge-R/2$ makes the second component strictly negative. Positive local equilibrium requires a positive combination of $U,T_X,T_Y$ to vanish.

## Whole sign sectors

1. At least one child has $y>0$. If both have $y\le0$, every axial torque is nonnegative. It is strictly positive whenever $\beta>0$ or some $y<0$. In the remaining case $\beta=0$ and both $y=0$, the coplanarity observation below excludes either child.
2. Call a child favorable for the radial test if either $(y\ge0,v\ge0,w>0)$ or $(y\le0,v\le0,w<0)$. Both children cannot be favorable: each gives $zy\ge0$, while $U_1>0$ if $\beta>0$. The perpendicular-parent endpoint is handled below.
3. Both children cannot satisfy $c\le-R/2$ and $w<0$, irrespective of the signs of $v,y$. Indeed $h^2-y^2=-R(2c+R)\ge0$. Because $|v|<1$, $h+vy>0$ throughout this interval. Thus $z<0$ and $-zc<0$ for each child, as is $U_2$. More generally, both children cannot simultaneously give $c(h+vy)/w\ge0$.

At the endpoint $\beta=0$ the parent has $\alpha=1$, $k=1-R$, and in the original $F$ frame its foot is exactly $(k,y_A,0)$. The coordinates of $u_F$ in the $A$ frame reduce to $(0,-1,0)$. The line $F$ lies in the affine plane $x=1-R$ in this frame: its direction has zero $x$ component and its unit foot has $x$ component $k$. A child with $y=0$ must have $c=-1$, since $c\le1-R<1$. Its line also lies in $x=1-R$. The two lines intersect because their directions differ, violating their positive clearance. For any other favorable child, $zy=0$ requires $h=v=0$ since $vy\ge0$ and $y\ne0$. Its torque then points along $u_A$. If a pair of favorable children had vanishing radial components, their torques could not cancel $(0,-1,0)$.

Rule 1 excludes the ten unordered pairs of four negative-side quadrants with repetition. Rule 2 excludes the three unordered pairs of its two favorable octants. Their overlap consists of the pair with two negative favorable octants, giving twelve excluded pairs. For ordered children the count is $16+4-1=19$ of 64. This is a count of chart sectors, not of complete contact graphs. The rules apply to all boundary representations meeting the stated sign inequalities. Swapping $A,B$ and restoring the turning-frame convention gives the same necessary conditions at the other parent.
