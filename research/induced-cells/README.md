# Coupling the sine and half-angle of a spherical side

For each pair of oriented direction vectors, the [determinant constraints](../direction-area/sine_metric.md) use the variable $L=-16\log_2\sin c$, where $c\in(0,\pi)$ is their common spherical side length. The [half-side constraints](../half-side-cells/README.md) use $H=-16\log_2\tan^2(c/2)$ for the same pair. The two measurements obey

$$L=F(|H|),\qquad F(x)=x/2-16+16\log_2(1+2^{-x/16}).$$

This follows from $1/\sin c=(t+t^{-1})/2$ with $t=\tan(c/2)$. The even extension $F(|H|)=16\log_2((2^{H/32}+2^{-H/32})/2)$ is convex. At $H=16k$ its derivative is $(2^k-1)/(2(2^k+1))$. Its supporting lines at $H=\pm16k$ give global lower bounds. The correction $16\log_2(1+2^{-x/16})$ decreases on $x\ge0$, giving an upper bound on every interval $x\ge16k$, including $k=0$.

The [constraint generator](joined_sides.py) lowers the tangent intercepts and rounds the upper corrections upward. It obtains both integer bounds on $16\log_2(1+2^{-k})$ by comparing rational powers of $(2^k+1)/2^k$ with integer powers of two. All resulting inequalities use rational linear arithmetic.

The `joined-bands` profile also divides $0\le |H|\le128$ at $16,32,48,64,96$. On each closed interval the chord through the upper enclosures of $F$ at its endpoints lies above $F$, by convexity. The bounds on the correction in this profile are multiples of $1/8$, certified by raising the same rational to the power $128$.
