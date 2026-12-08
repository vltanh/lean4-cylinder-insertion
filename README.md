# Power-law lower bounds for cylinders tangent to a sphere, in Lean 4

[![Lean Action CI](https://github.com/vltanh/lean4-cylinder-insertion/actions/workflows/lean_action_ci.yml/badge.svg?branch=main)](https://github.com/vltanh/lean4-cylinder-insertion/actions/workflows/lean_action_ci.yml?query=branch%3Amain)

Place identical parallel cylinders in a ring around a unit ball. Each cylinder touches the ball and its two neighbors. As the ring grows, the radius of each cylinder is about $\pi/n$.

Matić, Radoičić and Spomer asked for the limit of $nR_n$, where $R_n$ is the best common radius when the cylinders may be rearranged. The Lean proof shows **$nR_n\to+\infty$** and certifies a packing with **$R_8>0.70667445568$**. [Manuscript (PDF)](docs/paper/main.pdf) · [Markdown manuscript](docs/paper/cylinder-packings.md) · [Problem 13.3](https://arxiv.org/html/2610.13972v2#S13)

![The parallel ring and the certified nonparallel packing of eight cylinders around the same unit ball, with common radii of about 0.61991 and above 0.70667445568.](docs/figures/cylinder-packings.png)

*The parallel ring uses vertical axes. The quaternion packing on the right tilts the axes and allows thicker cylinders. Both drawings show finite segments of the cylinders.*

## The radius bounds

Let $R_n$ be the supremal common radius of $n$ congruent infinite cylinders tangent to the unit ball with pairwise disjoint interiors. The nested construction gives $R_n\gg n^{-22/25}$ and gives $R_n\gg_q n^{-q}$ for every $q>q_*$. At the endpoint it gives

$$
R_n\gg n^{-q_*}(\log n)^{-q_*D},\qquad
q_*=\frac{21}{21+5\log(14)/\log(91)},\qquad
D=\frac{\log(91\cdot14^5)}{\log 5}.
$$

A packing based on rational quaternions gives the strict eight-cylinder bound $R_8>70667445568/10^{11}$. [Exact witness](docs/research/eight-cylinder-expansion/README.md)

## Definitions

A normalized axis is a line $p+\mathbb Rv$ with a unit foot $p$ perpendicular to its unit direction $v$. Dilation by $1+r$ turns normalized clearance $2r/(1+r)$ into physical clearance $2r$ for cylinders of radius $r$.

```lean
def Radii (n : ℕ) : Set ℝ := {r | 0 ≤ r ∧ HasClearance n (2 * r / (1 + r))}
def R (n : ℕ) : ℝ := sSup (Radii n)
```

[Lean definitions](CylinderPacking/Defs.lean) · [Euclidean distance equivalence](CylinderPacking/Asymptotic.lean)

## Results

The Challenge states the targets using the normalized-axis model. The Solution proves them in the namespace `CylinderPacking.Palomar`. [Challenge](Palomar/Challenge.lean) · [Solution](Palomar/Solution.lean) · [Statement alignment](docs/results.md)

| Declaration | Statement |
| --- | --- |
| `fixed_depth` | For every positive depth $L$, $R_n\gg_L n^{-q_L}$ with $q_L=21/(21+5(\log(14)/\log(91))(1-5^{-L}))$. |
| `above_endpoint` | Each exponent $q>q_*$ admits a power-law lower bound. |
| `rational_exponent` | $R_n\gg n^{-22/25}$. |
| `endpoint_with_log` | $R_n\gg n^{-q_*}(\log n)^{-q_*D}$. |
| `scaled_radius_diverges` | $nR_n$ tends to infinity. |
| `eight_radius` | $R_8>70667445568/10^{11}$. |

## Proof outline

Choose a family of tangent axes at a common inclination where the fifth-order term of the phase vanishes. Lewko's residues modulo $91$ rule out cube differences in the height indices, leaving a positive clearance at each scale.

When two axes first differ at some scale, the clearance at that scale dominates perturbations from finer scales. Counting the configurations and interpolating gives the fixed-depth estimates. A backward scale schedule reaches each final scale with an explicit logarithmic loss. The eight-cylinder witness follows from exact pairwise distance comparisons on rational quaternion frames.

| Stage | Lean |
| --- | --- |
| Angular separation and the phase estimate | [Asymptotic](CylinderPacking/Asymptotic.lean) |
| Avoiding cube differences | [CubeDigits](CylinderPacking/CubeDigits.lean) |
| Nested separation, counting, and interpolation | [Multiscale](CylinderPacking/Multiscale.lean), [Iteration](CylinderPacking/Iteration.lean) |
| Backward schedules and the endpoint estimate | [Endpoint](CylinderPacking/Endpoint.lean) |
| Rational quaternion witness | [EightWitness](CylinderPacking/EightWitness.lean) |

## Prior work

The regular ring has common radius $\sin(\pi/n)/(1-\sin(\pi/n))$. The manuscript establishes its optimality among packings with coplanar directions and describes equality. The exact unrestricted $R_8$ and insertion of a ninth cylinder at the eight-ring radius remain open. [Coplanar proof](docs/research/eight-cylinder-expansion/README.md#exact-optimum-for-coplanar-directions) · [Insertion roadmap](docs/insertion/ROADMAP.md)

Glazyrin records the upper bound $R_n=O(n^{-2/3})$. The sharp asymptotic order remains open. [Glazyrin, §1](https://arxiv.org/html/2611.00251v1#S1)

## Verification

Lean and Mathlib are pinned at `v4.36.0`. The axiom audit covers the library and Solution. Comparator checks the Solution against the standalone Challenge. [Verification guide](docs/verification.md)

```sh
lake exe cache get
lake build
lake env lean scripts/Audit.lean
python3 scripts/sync_challenge_defs.py --check
lake env lake comparator --config=Palomar/comparator.json
```

The independent arithmetic checks run with Python 3.

```sh
python3 scripts/verify_asymptotic.py
python3 scripts/verify_eight.py
```

[Comparator configuration](Palomar/comparator.json) · [Palomar metadata](Palomar/formalization.yaml)

## Layout

```text
CylinderPacking/  tangent-axis geometry, arithmetic certificates, and proofs
Palomar/          Challenge, Solution, Comparator configuration, and metadata
docs/             manuscript, figures, verification guide, and research notes
scripts/          axiom audit, definition sync, and arithmetic replays
```

[Library entry point](CylinderPacking.lean) · [Repository guide](docs/layout.md)

## Credits

The-Anh Vu-Le maintains the repository. [Credits](docs/CREDITS.md)

## License

[Apache-2.0](LICENSE).
