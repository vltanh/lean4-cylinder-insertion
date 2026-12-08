# Eight nearly parallel axes and the octagonal clearance gap

Let $q=153/200$. In any packing of nine unit-sphere tangent lines with clearance at least $q$, every set of eight axes satisfies
$$
  \forall\,|w|=1,\quad \max_i |u_i\times w|>81/1000,
  \qquad
  \max_{i<j}|u_i\times u_j|>139/1000.
$$
Directions may be parallel or oppositely oriented. The first inequality rules out eight axes lying within $4.64^\circ$ of one unoriented direction. The exact cutoff is $\arcsin(81/1000)$.

## Excluding a common direction cap

Suppose eight directions satisfy $|u_i\times w|\le a=81/1000$ for a unit $w$. Coorient them with $w$. Their unit feet have heights $z_i=p_i\cdot w$ satisfying $|z_i|\le a$, since $p_i\perp u_i$. Write $p_i=r_i b_i+z_iw$, with $b_i$ on the unit circle in $w^\perp$ and $1-h<r_i\le1$, where $h=1/300$. This follows by squaring $1-h<\sqrt{1-a^2}$.

Every pair of feet is at distance at least $q$. From the identity
$$
 |p_i-p_j|^2=(r_i-r_j)^2+r_i r_j|b_i-b_j|^2+(z_i-z_j)^2
$$
we get $|b_i-b_j|^2>q^2-4a^2-h^2$. Let $g_i$ denote the eight successive positive circular gaps. Each exceeds $0.766$, because
$$
  [2\sin(0.383)]^2<q^2-4a^2-h^2.
$$
Consequently $g_i<44/7-7(0.766)<0.924$. Each adjacent chord has length at most $2\sin(0.462)<0.9$, and $\cos(g_i/2)>1-0.462^2/2>0.893$. These inequalities are rational checks using $\pi<22/7$ and $\sin x\le x-x^3/6+x^5/120$ for $0\le x\le1$.

Let $p,v$ be the ninth unit foot and direction, and set $t=|v\times w|$. If $t\le8/15$, then $|p\cdot w|\le8/15$ and the horizontal projection of $p$ has norm greater than $0.845$. Its longitude lies within half a gap of some $b_i$. Hence
$$
 p\cdot p_i>
 (1-h)(0.845)(0.893)-a(8/15)
 >1-q^2/2.
$$
This would put two feet at distance less than $q$. Thus $t>8/15$.

Compare $A=w\times v$ and $B=u_i\times v$. Coorientation gives $|u_i-w|^2=2a_i^2/(1+u_i\cdot w)$ for $a_i=|u_i\times w|$, so $|A-B|\le |u_i-w|<0.082$. Their angle $\beta$ is acute since $|A-B|<|A|$. The distance of $A$ from the span of $B$ yields
$$
 \sin\beta\le |A-B|/|A|<0.082/(8/15)<0.154.
$$
In particular $\cos(\beta/2)>0.99$. With hats denoting normalization,
$$
 |\widehat B-\widehat A|=\sin\beta/\cos(\beta/2)
   <0.082/((8/15)(0.99)).
$$
The actual distance is $|(p_i-p)\cdot\widehat B|\ge q$. Since $\widehat A\perp w$, replacing $p_i$ by $b_i$ in its projection onto $\widehat A$ costs less than $h$. We obtain
$$
 |(b_i-p)\cdot\widehat A|
 >q-h-2\,\frac{0.082}{(8/15)(0.99)}>0.45.
$$
These are the planar distances of the eight $b_i$ from the projected ninth line in $w^\perp$. Its projection is a line because $t>0$. No adjacent circle points lie on opposite sides of it, since their chord is shorter than $0.9$. Their convex hull has distance greater than $0.45$ from this line. All gaps are less than $\pi$, and the chord across each gap is at distance $\cos(g_i/2)>0.893$ from the center. Therefore the hull contains the concentric disk of radius $0.893$. Every point of the unit disk lies within $0.107$ of the hull, including the projected ninth foot on the projected line. This contradiction proves the cap bound.

## A separated pair among every eight

Suppose instead that all pairwise cross-product norms of the eight are at most $b=139/1000$. Coorient the directions with the first. All pairwise angles are acute, since each direction is within $\arcsin b<\pi/4$ of the first. All oriented pairwise chords are therefore shorter than $0.14$, by $2(1-\sqrt{1-b^2})<0.14^2$.

Let $x$ be the point of the convex hull closest to the origin. The hull lies in an open hemisphere, so $x\ne0$, and minimality gives $x\cdot u_i\ge |x|^2$ for all $i$. In a convex representation of $x$ only equality points can have positive weight. Because these points lie in the plane $x\cdot y=|x|^2$, planar Carathéodory gives $x=\sum\lambda_i u_i$ with at most three nonzero weights. As $\sum_{i<j}\lambda_i\lambda_j\le1/3$,
$$
 |x|^2=1-\sum_{i<j}\lambda_i\lambda_j|u_i-u_j|^2
 \ge 1-0.14^2/3 .
$$
Every direction has scalar product at least $|x|$ with $w=x/|x|$. All eight thus satisfy $|w\times u_i|\le0.14/\sqrt3<0.081$, contrary to the cap bound.

The separated pair and the [eight-direction band exclusion](improved-band.md) give the [clearance deficit of $8\cdot10^{-11}$ for monochromatic convex boundary octagons](boundary-cycles.md). The [exact arithmetic replay](check_strengthened_gap.py) verifies the numerical comparisons.
