# Power-law lower bounds for cylinders tangent to a sphere

For congruent infinite circular cylinders tangent to the unit ball, let $R_n$ be the supremal common radius with pairwise disjoint interiors. A nested tangent-line construction gives $R_n\gg n^{-22/25}$ and therefore $nR_n\to+\infty$, answering Problem 13.3 of Matić, Radoičić and Spomer. An exact rational configuration gives $R_8>0.70667445568$. [Manuscript](docs/paper/main.pdf) · [LaTeX source and build instructions](docs/paper/README.md)

## Results

Put $\beta=\log(14)/\log(91)$, $q_*=21/(21+5\beta)$, and $D=\log(91\cdot14^5)/\log 5$. Each asymptotic lower bound holds for all sufficiently large $n$ with a positive constant.

| Lean declaration in `CylinderPacking.Palomar` | Statement |
| --- | --- |
| `fixed_depth` | For each $L\ge1$, $R_n\gg_L n^{-q_L}$, where $q_L=21/(21+5\beta(1-5^{-L}))$. |
| `above_endpoint` | For each $q>q_*$, $R_n\gg_q n^{-q}$. |
| `rational_exponent` | $R_n\gg n^{-22/25}$. |
| `endpoint_with_log` | $R_n\gg n^{-q_*}(\log n)^{-Dq_*}$. |
| `scaled_radius_diverges` | $nR_n\to+\infty$. |
| `eight_radius` | $R_8>70667445568/10^{11}$. |

## Geometry and proof

A normalized axis is $p+\mathbb Rv$, with $p$ and $v$ perpendicular unit vectors. A feasible radius $r$ requires every pair of points on distinct normalized axes to have distance at least $2r/(1+r)$. Dilation by $1+r$ converts them to axes of tangent cylinders of radius $r$. [Lean definitions](CylinderPacking/Defs.lean) · [Euclidean distance equivalence](CylinderPacking/Asymptotic.lean)

The axes in the asymptotic construction have a common inclination at which the fifth-order phase term vanishes. Lewko's residues modulo $91$ keep the height differences away from cubes of the longitude indices. At the first differing scale the resulting clearance dominates the tails of all smaller blocks. A backward scale schedule reaches each final scale and gives the endpoint with a logarithmic loss. The eight-cylinder construction rotates and reflects rational quaternion frames and checks the projected pairwise distances by exact arithmetic.

| Proof component | Lean |
| --- | --- |
| Radix digits and cubic congruences | [CubeDigits](CylinderPacking/CubeDigits.lean) |
| Angular separation, seventh-order phase estimate, and one-scale packing | [Asymptotic](CylinderPacking/Asymptotic.lean) |
| Interpolation and divergence | [Iteration](CylinderPacking/Iteration.lean) |
| Uniform nested clearance and fixed-depth estimates | [Multiscale](CylinderPacking/Multiscale.lean) |
| Backward schedules and the logarithmic loss | [Endpoint](CylinderPacking/Endpoint.lean) |
| Rational quaternion certificate | [EightWitness](CylinderPacking/EightWitness.lean) |

## Related results

The regular parallel ring has radius $\omega_n=\sin(\pi/n)/(1-\sin(\pi/n))$. The manuscript proves that $\omega_n$ is optimal among packings with coplanar axis directions and describes the equality cases. Glazyrin records the general upper bound $R_n=O(n^{-2/3})$. The exact unrestricted $R_8$, the sharp asymptotic order, and the feasibility of nine cylinders of radius $\omega_8$ remain open. [Coplanar proof](research/eight-cylinder-expansion/README.md#exact-optimum-for-coplanar-directions) · [Matić, Radoičić and Spomer, §13](https://arxiv.org/html/2610.13972v2#S13) · [Glazyrin, §1](https://arxiv.org/html/2611.00251v1#S1)

An independent triangle-free graph proof gives the weaker $\Omega(\log n/n)$ bound. The Lean library derives that bound from the one-scale packing. [Graph proof](research/asymptotic/logarithmic-proof.md) · [Lean corollary](CylinderPacking/Iteration.lean)

## Verification

Lean and Mathlib are pinned at `v4.36.0`. The axiom audit covers the proof library and Solution. Comparator matches the independent Challenge with the Solution and checks the exported proof. [Challenge](Palomar/Challenge.lean) · [Solution](Palomar/Solution.lean) · [Comparator](Palomar/comparator.json) · [Metadata](Palomar/formalization.yaml)

```sh
lake exe cache get
lake build
lake env lean scripts/Audit.lean
python3 scripts/sync_challenge_defs.py --check
lake env lake comparator --config=Palomar/comparator.json
python3 research/asymptotic/verify.py
python3 research/eight-cylinder-expansion/verify_eight.py
```

The [manuscript directory](docs/paper/) contains the PDF and TeX sources. The [research roadmap](ROADMAP.md) and [case ledger](checkpoint/) concern the separate nine-cylinder insertion problem.

[Credits](docs/CREDITS.md) · [Apache-2.0 license](LICENSE)
