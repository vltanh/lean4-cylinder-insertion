# Three-foot inequalities for the two-point marginals

The [degree-eight pair distribution](degree-limit.json) assigns mass one to a region of pair types that can contain at most 20 of the 36 pairs among nine tangent axes. The same inequality detects the 35-atom degree-twelve distribution at clearance $0.780$. It uses simultaneous triples of feet, so it is compatible with the [positive degree-bounded moments](degree_limit.md) of both distributions.

## A triangle-free set of pairs

At a foot $p_i$ use the orthonormal frame $(p_i\times u_i,p_i,u_i)$. For an edge $ij$ record the coordinates of $p_j$ in that frame, taking the absolute values of its first and third coordinates. With $x=\cos\alpha$, $s=\sin\alpha$, $y=\cos\gamma$, $t=\sin\gamma$, $z=\cos\beta$, write $c=xy-zst$. The rotation matrix and its transpose give the two endpoint signatures, stored as $(c,a,b)$ with the third coordinate squared,

$$
 (c,|xzt+sy|,t^2(1-z^2)),\qquad (c,|szy+xt|,s^2(1-z^2)).
$$

Each signature satisfies $c^2+a^2+b=1$. For a selected support, mark an edge if at **each** endpoint its three coordinates $(c,a,\sqrt b)$ are within $\eta$ componentwise of some support signature. Either endpoint ordering is permitted. Every selected support atom is marked.

If a marked triangle exists, the two edges from one vertex have approximating signatures $(c,a,b)$ and $(f,h,k)$. The third foot dot is within $6\eta$ of some

$$ cf\ \pm ah\ \pm\sqrt{bk}. $$

Indeed all unit-vector coordinates have absolute value at most one, so the product in each coordinate changes by at most $2\eta$. The third edge also puts its foot dot within $\eta$ of a selected support dot. [The exact checker](triple_cut.py) compares every candidate with every such dot and certifies separation strictly greater than $7\eta$ using rational squaring. Hence the marked graph is triangle-free. Mantel's theorem gives at most $\lfloor9^2/4\rfloor=20$ marked edges, and any mixture of nine-axis pair marginals assigns the region mass at most $5/9$.

| Pair distribution and selected atoms | Coordinate radius $\eta$ | Marked mass, lower bound | Excess above $5/9$, lower bound |
|---|---:|---:|---:|
| Degree 8, all 23 | $3/10^7$ | $1$ | $4/9$ |
| Degree 8, 10 selected | $3/10^4$ | $2976712/4999999$ | $1790413/44999991$ |
| Degree 12 at $0.780$, all 35 | $3/10^7$ | $1$ | $4/9$ |
| Degree 12 at $0.780$, 16 selected | $1/10^4$ | $6454798921/9999999999$ | $899243366/9999999999$ |

The replay defaults to `degree-limit.json` and accepts a replacement certificate path. For the two wider regions pass the following options, using the corresponding input file. Indices start at zero.

```sh
python3 triple_cut.py --radius 3/10000 --indices 0 4 5 8 14 16 17 18 19 22
python3 triple_cut.py degree-limit12.json --radius 1/10000 --indices 1 3 4 8 12 13 15 17 21 23 25 27 28 29 33 34
```

## A cut using only foot dots

Let $S$ be the degree-eight support's set of foot dots and $U$ the union of closed intervals of radius $0.006$ about $S$. Its smallest $|s+t|$ over $s,t\in S$ is $28843564861/1292964676250>0.022$. Thus $a,b\in U$ implies $|a+b|>0.01$. For nine axes at the target clearance let $A$ count pairs with $|p_i+p_j|\le0.01$ and $B$ count pairs with foot dot outside $U$.

The $A$ pairs form a matching, since two partners of the same foot would have distance at most $0.02$. For each such pair and each of the seven remaining feet $p_k$,

$$ |p_i\cdot p_k+p_j\cdot p_k|\le |p_i+p_j|\le0.01. $$

At least one of the two incident correlations is outside $U$. Each edge counted by $B$ can be charged at most twice, once at each endpoint. Hence $7A\le2B$. The degree-eight marginal has mass $208933/9999998$ on the near-antipodal pairs and zero outside $U$, violating the normalized inequality by $1462531/9999998$.
