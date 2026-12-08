# Excluding a neighborhood of tangency feet for all line directions

The 49 rational controls give one separated set of tangency feet for each inscribable nine-vertex hull type. At clearance $153/200$, none of these sets supports a packing, even if each foot moves independently through a closed spherical cap of **chord radius $1/14$** and all nine line directions are chosen freely. The caps may include other hull types. They supply local exclusions and leave open other realizations of each type.

The same test rules out the feet of the refined rational nine-axis packing at clearance $153/200$ with independent chord radius $1/425$. This last packing does attain the smaller clearance $759276791/10^9$.

## A pair test covering two entire angular intervals

At a reference unit foot $p$, take the perpendicular unit tangent basis $u,v$ from the other two columns of its quaternion rotation matrix. Every unoriented tangent direction has a representative of one of the forms $U(s)=u+sv$ or $U(s)=v+su$, with $-1\le s\le1$. A rotation $R$ of minimal angle sending $p$ to a candidate foot $p'$ transports the full pencil of tangent directions and satisfies $\|R-I\|_{\mathrm{op}}=\|p'-p\|$. This follows from the chord formula on the plane of rotation. Different feet may use independent rotations.

Choose a rational parameter $a$ for the line based at $p$ and parameter $b$ for the one based at $q$. The two points $p+aU(s)$ and $q+bV(t)$ belong to these lines. For a pair of closed slope intervals $I,J$, the maximum of the central point separation

$$
\|p+aU(s)-q-bV(t)\|
$$

is bounded by its largest value at the four corners. The displacement is affine in both variables and the norm is convex. Moving both feet by chords at most $\rho$ increases this bound by at most

$$
\rho\bigl(\max_{s\in I}\|p+aU(s)\|+\max_{t\in J}\|q+bV(t)\|\bigr).
$$

Each maximum in the latter expression also occurs at an endpoint. Its square is $1+a^2\|U(s)\|^2$, or its $b$ analogue. The verifier uses upward rational square-root bounds obtained with integer square roots. If the corner maximum plus this error is strictly below the clearance, no two lines in those intervals can be selected at these feet. This strict test applies to parallel, skew and coincident lines. The parameters $a,b$ are suggested by the closest central lines at the interval midpoints and rounded to rationals; only the corner inequalities and the error bound enter the exclusion.

## Exhausting the choices

Start each foot with its two complete slope charts. Select one chart interval for a foot, keep all intervals for each remaining foot that have survived every pair test so far, and recursively try each choice. An empty domain ends that branch. When a full tuple of surviving intervals remains, replace each interval by both closed dyadic halves and search their product. Any tuple reaching the depth limit is reported as unresolved. The upper bound is proved only if every branch ends in a certified conflict.

With Python 3.9 or newer, run from this directory:

```sh
python bearings.py controls.json --radius 1/14 --depth 7
python bearings.py ../packing-witness/nine-refined.json --radius 1/425 --depth 9
```

The first run excludes 49 neighborhoods after 105,185 distinct angular box-pair tests. The second excludes one neighborhood after 5,068 tests. The geometry and comparison steps use exact integer or rational arithmetic. Rotations and relabelings of each whole product neighborhood inherit the result.

For a separate positive check, run the repository's exact packing verifier on the refined witness. The angular cover with zero radius must also leave a surviving tuple at its certified lower clearance:

```sh
python ../packing-witness/verify.py ../packing-witness/nine-refined.json
python bearings.py ../packing-witness/nine-refined.json --radius 0 --threshold 759276791/1000000000
```

The last command reports a surviving box and exits with status 1, as expected for the exclusion checker. The exact packing verifier certifies the lower bound.
