# Shared half-sides from spherical excess

Let a nondegenerate triangle on the unit sphere have interior angles \(A,B,C\) and opposite minor-arc side lengths \(a,b,c\). Put
\[
 e=(A+B+C-\pi)/2,\qquad x=A-e,\qquad y=B-e,\qquad z=C-e .
\]
The numbers \(e,x,y,z\) are half the positive spherical excesses of the triangle and of the three triangles obtained by reversing one vertex. They sum to \(\pi\).

The angle form of the spherical cosine law gives \(\cos a=(\cos A+\cos B\cos C)/(\sin B\sin C)\). Factoring \(1-\cos a\) and \(1+\cos a\) gives
\[
 \sin^2(a/2)=\frac{\sin e\sin x}{\sin B\sin C},\qquad
 \cos^2(a/2)=\frac{\sin y\sin z}{\sin B\sin C}.
\]
In particular \(\tan^2(a/2)=\sin e\sin x/(\sin y\sin z)\).

Use \(F(t)=-16\log_2(\sin t)\) and the signed variable \(K_a=-16\log_2(\tan(a/2))\). Every incident triangle shares one \(K_a\) for its side, satisfying
\[
 2 K_a=F(e)+F(x)-F(y)-F(z).
\]
Cycling the angles gives the two other identities. If the angular system also uses \(L_a=-16\log_2(\sin a)\), then \(|K_a|-16\le L_a\le |K_a|\), since \(L_a=16\log_2((2^{K_a/16}+2^{-K_a/16})/2)\).

The angular system measures its variables in degrees. The checker forms the four doubled half-excesses directly from the three angle expressions. It bounds each log-sine value using the same rational Taylor and integer-power comparison as the shared sine equations, at cutoffs from 1 to 87 degrees. Every relation above is then a rational linear equality or inequality with finite Boolean choices. [Angular implementation](half_side.py) · [Log-sine bounds](sine_metric.py)
