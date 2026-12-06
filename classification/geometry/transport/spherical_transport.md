# Spherical transport constraints for the unrestricted metric problem

Let $d=2\sin(\pi/8)$, let $u_i$ be any choice of orientation for the axis directions, and put $m_i=p_i\times u_i$ where $p_i$ is the unit tangency foot. Thus $m_i$ is a unit tangent vector to the **direction sphere** at $u_i$. Only distinct, nonantipodal direction pairs occur in the geometric formulas below. Parallel axes in a common open cap are treated at the end of the pair argument.

## A tangent-plane bound

Write $h_{ij}=(u_j-(u_i\cdot u_j)u_i)/\sin\theta_{ij}$ for the unit initial tangent on the short great-circle arc from $u_i$ to $u_j$. If the signed line clearance is $D_{ij}$, the scalar triple product gives

$$D_{ij}=m_i\cdot h_{ij}+m_j\cdot h_{ji}.$$

Parallel transport from $u_j$ to $u_i$ along this arc maps $h_{ji}$ to $-h_{ij}$. Thus $|D_{ij}|\le\|m_i-\operatorname{PT}_{j\to i}m_j\|$. At threshold, the circular separation of those two vectors in one tangent plane is at least $\pi/4$. For identical oriented directions their true clearance is exactly $\|m_i-m_j\|$, giving the same necessary separation in the common tangent plane.

Choose any reference pole $b$ antipodal to none of the directions. Transport all nine moments to $T_bS^2$ along short arcs and list them in increasing order of angle, with cyclic gaps $g_i$ summing to $2\pi$. For an adjacent pair the comparison of its two transports differs by the oriented spherical area $E_i$ of the triangle of directions through $b$. This is the sphere holonomy formula, obtained by following each tangent of a geodesic triangle to the next edge: total exterior turning is $2\pi-E_i$, while parallel transport preserves the angle to the current edge. The triangle's unsigned area, when all directions lie in a hemisphere about $b$, obeys

$$\tan(|E_i|/2)=\frac{|b\cdot(u_i\times u_j)|}{1+b\cdot u_i+b\cdot u_j+u_i\cdot u_j}$$

when the denominator is positive. For example this follows by writing $u_i,u_j$ at polar distances $t_i,t_j$ and azimuth difference $\Delta$ about $b$, applying the spherical cosine rule (or the spherical excess formula). Equivalently $E_i=2\arg(1+k\exp(i\Delta))$ with $k=\tan(t_i/2)\tan(t_j/2)$, up to the orientation convention.

Therefore if **all** these triangular areas between any pair of directions are strictly less than $\pi/36$ (five degrees), two transported moments have gap at most $2\pi/9$; their actual parallel-transport angle is less than $2\pi/9+\pi/36=\pi/4$. This excludes the entire arrangement, independent of its chirality signature. More generally the nine successive gaps require $\sum_i |E_i|\ge\pi/4$, since each local separation is at most $g_i+|E_i|$. With $|E_i|<\pi/4$, a consistent choice of signed areas along the cycle gives $g_i-E_i\ge\pi/4$ term by term, since $g_i-E_i>-\pi/4$ and its distance modulo $2\pi$ from zero is at least $\pi/4$. In this convention $\sum_i E_i\le-\pi/4$.

## A closed cap excluded for every sign and direction partition

If all axes admit orientations into a spherical cap of radius $\rho<\pi/2$ about $b$, the absolute value of the argument of $1+k\exp(i\Delta)$ is at most $\arcsin k\le\arcsin(\tan^2(\rho/2))$. The extremum follows from the tangents to the circle of radius $k$ about $1$. Consequently the following entire closed case is excluded:

$$\rho\le 2\arctan\sqrt{\sin(\pi/72)}=23.59359477\ldots{}^\circ.$$

For the endpoint, each cyclic gap must be at least $\pi/4-\pi/36=2\pi/9$, and the gap sum forces all of them to equal $2\pi/9$. Every successive triangle has area of absolute value $\pi/36$ and the same sign, which is required to increase its $2\pi/9$ gap to $\pi/4$. Equality in the tangent-circle extremum forces both directions to lie on the cap rim and the signed azimuth increment, with this same sign, to have magnitude $\arccos(-\sin(\pi/72))=37\pi/72$. Nine such increments cannot close around the rim since $9(37\pi/72)$ is not an integer multiple of $2\pi$. This resolves equality as well. A repeated direction would give zero area for an adjacent pair if its pair occurs consecutively and otherwise leaves the same rim-cycle contradiction.

## A neighborhood of the coplanar direction case

Suppose that all nine unoriented directions make angle at most $\epsilon=0.5^\circ$ with the same plane. Their nonzero projections to the plane give nine angles modulo $\pi$. A largest angular gap is at least $\pi/9$; cut it at its midpoint and orient the projections on the resulting half-circle. An in-plane pole $b$ then places all projected azimuths within $80^\circ$ of $b$. With $h=\cos\epsilon\cos80^\circ$, all $b\cdot u_i\ge h>0$. For any pair $1+u_i\cdot u_j\ge 2h^2$ by the unit-vector sum. In orthonormal coordinates along $b$, the perpendicular direction in the plane and the plane normal, the scalar triple product satisfies $|b\cdot(u_i\times u_j)|\le 2\sin\epsilon\sin80^\circ$. Thus

$$\tan(|E|/2)\le\frac{\sin(0.5^\circ)\sin80^\circ}{h(1+h)}<\tan(2.5^\circ).$$

For explicit rational comparisons use $\sin(0.5^\circ)<0.00873$, $\sin80^\circ<0.985$, $h>0.1735$ and $\tan(2.5^\circ)>0.0436$. The accompanying exact rational checker verifies these strict enclosures. The five-degree test excludes this full band, including placements with nine distinct noncoplanar directions.

## Convex positive cycles

A separate summation applies to any coherently oriented polygon cycle for which every signed clearance on its edges is positive (or every one negative). Let $\delta_i$ be its unsigned exterior turn. Then

$$k d\le \sum_i\|h_{i,i-1}+h_{i,i+1}\|=2\sum_i\sin(\delta_i/2).$$

If the directions form a nondegenerate convex spherical polygon in an open hemisphere in that order, its turns sum to $2\pi-\operatorname{area}$, hence $kd\le2k\sin((2\pi-\operatorname{area})/(2k))$. No such cycle can have eight or more vertices. A seven-vertex cycle requires area at most $\pi/4$. The calculation also applies to a weakly convex polygon by retaining distinct collinear boundary vertices, which contribute zero exterior turn.

If a whole oriented sign matrix is positive, the directions lie in an open hemisphere. An origin-centered nonnegative dependence $\sum w_i u_i=0$ would give $0=2(\sum w_i u_i)\cdot(\sum w_i m_i)=2\sum_{i<j}w_iw_j(m_i\cdot u_j+m_j\cdot u_i)>0$. A dependence cannot be supported on one direction. This proves the convex cycle exclusion applies to its hemispherical convex hull or any subset in convex position. It does not require that all sets of eight directions be in convex position.
