# Only one vertex of a parallel triple can be isolated

Say that a line *isolates* a foot of a parallel triple if that foot is the only one on its side in the signed height comparison to the line. At the required distance $d=2\sin(\pi/8)$, in any nine-line configuration at most one of the three feet can ever be isolated. The argument applies with or without other parallel bundles.

The projected-sign altitude argument proves that at most two vertices can be isolated. It also proves that when any partner bundle segregates from the triple, at most one vertex can be isolated. For a contradiction suppose exactly two vertices are isolated. No partner bundle segregates, so every one of the six outside lines isolates one of these two vertices. At least three isolate the same vertex $P$.

All three pairwise chords of the triple have length at least $2d$. Indeed each pair contains at least one of the two isolated vertices, and a line isolating that vertex gives a height separation of at least $2d$ from the other vertex. In particular the remaining two feet $S,T$ have angular separation at least $2\arcsin d$. All angles here are on the unit transverse circle.

Take the common triple direction vertical. For one of the three outside lines isolating $P$, project horizontally and choose its horizontal unit normal $n$ toward $P$. Write the projected line as $n\cdot x=y$. Its separation from $P,S,T$ gives
$$
n\cdot P\ge y+d,\qquad (-n)\cdot S,\ (-n)\cdot T\ge d-y.
$$
Thus $|y|\le1-d<0.235$. The cap about $-n$ containing $S,T$ has angular radius $A=\arccos(d-y)\le\arccos(2d-1)<1.020$ radians. Take the azimuth reference for $n$ opposite the midpoint of the short $S,T$ arc and write its offset as $a$. With $\theta\ge\arcsin d>0.870$ the half-span of those two feet, the two endpoints give $|a|+\theta\le A$. Therefore
$$
|a|<0.150,\qquad y\ge d-\cos(0.870+|a|).
$$
Also $y\ge d-\sqrt{1-d^2}>0.120$. Put $y=\cos g$, taking $|g|<\pi$. It follows that $1.333<|g|<1.452$. The decimal bounds follow, for example, from $d>0.765$, $\sin(0.870)<0.765$, $\cos(1.020)<0.53$, $\cos(1.333)>0.235$ and $\cos(1.452)<0.120$.

Set $h=z\times n$. Orient each outside axis to have a positive horizontal direction along $h$. Its tangent frame has the form
$$
u=h\sin b+z\cos b,\qquad p=n\cos g+(h\cos b-z\sin b)\sin g,\qquad 0\le b\le\pi .
$$
The *same* azimuth reference applies to all three isolating lines because $S,T$ are fixed. Thus their poses must be three distinct compatible cells of this single three-dimensional domain.

The verifier divides $a$ into six bins, each signed $g$ interval into six bins, and $b$ into thirty bins covering $[0,22/7]$. It rejects $a,g$ cells only when an upper bound on $\cos g$ is below the required lower bound in $|a|$. The integer tangent-frame construction, trigonometric bounds, norm errors, and explicit close-point test are the same as in the five-parallel verifier. It checks that the interior of each cell cannot contain two separated lines, then tests every pair of distinct cells by integer inequalities for a pair of points at distance below $153/200<d$. The surviving graph is triangle-free.

~~~
g++ -O3 -std=c++17 -fsanitize=undefined -fno-sanitize-recover=undefined verify_one.cpp -lgmpxx -lgmp -o verify_one
./verify_one
~~~

In particular any target witness having a triple has two members of that triple whose coherent signs to all other axes agree. In the canonical even graph these two vertices are literal twins on the other seven vertices. Two opposite sign rows there would disagree on seven entries, which would give them different degree parities.
