# Anchoring the nearest pair of tangency feet

Suppose two feet have chord at most one and their two lines have distance at least $a=0.7653$. This includes a globally closest pair once the short-pair existence bound is available. Write
$$
 p=(c,h,0),\qquad q=(c,-h,0),\qquad c=\sqrt{1-h^2},\qquad a/2\le h\le1/2 .
$$
If the lines are skew, orient the common normal $n=(A,B,C)$ so $B\ge a/(2h)$. Their two directions are the spans of $p\times n$ and $q\times n$. Conversely every such $n$ and $h$ gives a valid pair. For $C\ne0$ their distance is $2hB$. When $C=0$, both directions are perpendicular to the foot plane and their distance is $2h$. The cross products never vanish: $|p\cdot n|=1$ or $|q\cdot n|=1$ would imply $|B|=h< a/(2h)$. Every parallel pair with these feet is represented by $n=(0,1,0)$. The closed chart can use $h$, $B$ and an angle on the circle $A^2+C^2=1-B^2$. If the pair is chosen globally closest, retain $\|p_i-p_j\|\ge2h$ on all other pairs.

The acute angle $\psi$ between the directions satisfies
$$
 \tan\psi=\frac{2ch|C|}{B^2-h^2+c^2 C^2} .
$$
The numerator is $|n\cdot(p\times q)|$ and the positive denominator is $(p\times n)\cdot(q\times n)$. At given $h,B$ the ratio increases on $0\le|C|\le\sqrt{1-B^2}$, since $B^2(2-h^2)\ge 7a^2/4>1$. At the endpoint the numerator decreases and the denominator increases with $B$. Substituting $B=a/(2h)$ gives
$$
 \tan\psi\le
 \frac{c\sqrt{4h^2-a^2}}{1-2h^2+a^2/4}
 \le \frac{\sqrt{3(1-a^2)}}{1+a^2/2}.
$$
For the last inequality, the numerator squared $(1-h^2)(4h^2-a^2)$ increases through $h=1/2$, and the positive denominator decreases. Hence $\psi<40.8^\circ$. The formula is sharp when $h=1/2$, $B=a$ and $A=0$.

## Which inequalities are still needed?

Label the globally closest feet 0 and 1 and require their lines to clear the eight-ring threshold $d$. If one of the other 35 line-distance inequalities is omitted, the remaining system has a rational solution. This holds even when all four direction-cap obstructions, the three short-chord path restrictions, and the seven larger short-foot templates are imposed. The controls also satisfy a reflected-distance template. These are controls for direct geometric feasibility. Extra conditions that select special contact representatives can change the system.

There are two omitted-edge types under permutations preserving the unordered anchor. It can have one endpoint at the anchor or both endpoints outside it. For each type, the [integer quaternions](anchor-controls.json) give exact tangent axes. They have a unique closest foot pair at chord strictly between 0.769 and 1. All 35 retained line distances exceed 0.76579, which is above $d$. The omitted edge has foot chord greater than one and line distance below 0.61. Each of the other labeled cases follows by a permutation preserving the anchor.

Run `python3 check_anchor.py` to verify the rational controls. To certify cap occupancy the checker exhibits a pair at angle larger than twice the cap half-angle within every subset of the forbidden size. All short-chord graphs through cutoff 0.7686 are empty. The seven-template short graph embeds in mask 4067601152 and the reflected graph contains mask 1933127840. The replay checks both embeddings directly with the supplied permutations.
