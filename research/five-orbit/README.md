# A regular five-axis orbit admits at most two further axes

Suppose five lines in a tangent-axis packing can be independently rotated about the center of the sphere to the five members of an order-five rotation orbit. Allow each correcting rotation to have operator-norm distance at most \(\varepsilon=3/1000\) from the identity (rotation angle at most \(2\arcsin(3/2000)\), about 0.172°). If every pair of axes has distance at least \(d_0=7653/10000\), the packing has at most seven axes. This applies to arbitrary additional tangent axes, including parallels, and in particular at the larger octagonal clearance.

Choose the positive rotation axis so that the common axial coordinate of the five corrected feet is nonnegative. Every additional foot has axial coordinate **strictly below \(-19/25\)**. The [three-foot cap theorem](../foot-triples/cap.md) allows at most two feet there since \(d_0^2>366/625\).

## Coordinates

Write \(u\) for the unit direction, \(p\) for the tangency foot and \(m=p\times u\). Before a rotation about the vertical axis, use
\[
u=(\cos a,0,\sin a),\quad
p=(-\sin a\cos c,\sin c,\cos a\cos c),\quad
m=(\sin a\sin c,\cos c,-\cos a\sin c).
\]
For the orbit generator, orient the line upward and choose its azimuth as zero. Reflecting across a vertical plane if necessary makes \(\sin c\ge0\). Thus \(a,c\in[0,\pi/2]\). For the outsider use parameters \(b\in[0,\pi/2]\), \(f\in[0,2\pi]\) and an additional vertical rotation by \(\phi\). The cyclic symmetry puts \(\phi\) in \([0,2\pi/5]\). The checker covers the larger interval \([0,\pi/2]\).

## Bounds under independent rotations

Write \(W=u\times v\) and \(N=m\cdot v+u\cdot m'\). For an actual pair, \(|N|=|(p-p')\cdot W|\), hence \(|N|\ge d_0\|W\|\), also when \(W=0\). If \(k\in\{1,2\}\) frames are corrected, each changed unit vector moves by at most \(\varepsilon\). Telescoping the products gives \(\|W-W_{\rm corr}\|\le k\varepsilon\) and \(|N-N_{\rm corr}|\le 2k\varepsilon\). Thus every corrected pair satisfies
\[
 |N_{\rm corr}| + 3k\varepsilon \ge d_0\|W_{\rm corr}\|.
\]
An outsider and a corrected member must also have foot chord at least \(d_0-\varepsilon\). These bounds hold for vertical axes and all parallel pairs.

For two adjacent corrected orbit members put \(h=\sin a\), \(q=\cos(2\pi/5)\). The absolute reciprocal product is \(2|m_z|h(1-q)\) and the cross product has squared norm
\[
 (\cos a\sin(2\pi/5))^2 + (\sin a\cos a(1-q))^2.
\]
The replay uses the padded inequality with \(k=2\).

To test the outsider against the five anchors, put \(\theta=\phi+2\pi j/5\) for \(0\le j<5\). Let \(R_\theta\) denote vertical rotation through \(\theta\). Rotate the outsider's reference frame \((p',v,m')\) by \(R_\theta\). Each pair of an orbit member and the outsider satisfies the following bounds in the corrected coordinates.
\[
 2(1-p\cdot R_\theta p')\ge (d_0-\varepsilon)^2,\qquad
 (|m\cdot R_\theta v+u\cdot R_\theta m'|+3\varepsilon)^2\ge d_0^2\,\|u\times R_\theta v\|^2 .
\]
The squared cross-product norm equals
\[
 (\cos b\sin\theta)^2+(\sin a\cos b\cos\theta-\cos a\sin b)^2.
\]
The checker expands each dot product by multiplying the displayed frame coordinates.

## Replay

Run from the repository root.

```sh
c++ -std=c++17 -O3 -fsanitize=undefined -fno-sanitize-recover=all research/five-orbit/check.cpp -o /tmp/cylinder-five-orbit
/tmp/cylinder-five-orbit
```

The five angle coordinates are covered by closed rational half-angle boxes. On each quadrant \(t=\tan(\alpha/2)\in[0,1]\) gives \(\sin\alpha=2t/(1+t^2)\), \(\cos\alpha=(1-t^2)/(1+t^2)\); the four quadrants for \(f\) use sign changes and exchanges. Monotonicity bounds both functions at the endpoints. The code encloses rational values on a grid with denominator \(2^{23}\), checks the pentagonal trigonometric constants by squaring, and compares squared reciprocal products using 128-bit integers.

A box is discarded only when a strict bound violates one of the necessary inequalities or places the outsider foot below \(-19/25\). Every other box splits into two closed halves along a longest coordinate. The replay visits 10,331,044 boxes to maximum depth 52. An unresolved box causes failure.
