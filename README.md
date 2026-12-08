# Power-law lower bounds for cylinders tangent to a sphere, in Lean 4

[![Lean Action CI](https://github.com/vltanh/lean4-cylinder-insertion/actions/workflows/lean_action_ci.yml/badge.svg?branch=main)](https://github.com/vltanh/lean4-cylinder-insertion/actions/workflows/lean_action_ci.yml?query=branch%3Amain)

## The question

Surround a unit ball with identical infinite cylinders that touch the ball and
have disjoint interiors. The simplest arrangement is a ring of parallel
cylinders. With $n$ cylinders in the ring, their radius is about $\pi/n$.

**Can rearranging the cylinders make the common radius much larger than the
ring's as $n$ grows?** Matić, Radoičić and Spomer ask for the limit of $nR_n$,
where $R_n$ is the best common radius. [Problem 13.3](https://arxiv.org/html/2610.13972v2#S13)

A nested packing gives $R_n\gg n^{-22/25}$, so **$nR_n\to+\infty$**.
At a fixed size of eight cylinders, rational quaternion coordinates give
**$R_8>0.70667445568$**. [Manuscript](docs/paper/main.pdf) · [LaTeX source and build instructions](docs/paper/README.md)

![Two packings of eight cylinders around a unit ball. The blue parallel ring has common radius about 0.61991. The tilted blue and orange quaternion packing has common radius above 0.70667445568.](docs/figures/cylinder-packings.png)

*The cylinders are drawn as translucent segments of equal length. In the right
panel, blue and orange distinguish the orbits of the quaternion frames.*

## Try the eight-cylinder certificate

From the repository root, run the exact arithmetic check with Python 3.

```sh
python3 research/eight-cylinder-expansion/verify_eight.py
```

The checker reconstructs the tangent axes from integer quaternion coordinates
and verifies the squared distance of every pair by rational cross products.
[Witness coordinates and proof](research/eight-cylinder-expansion/README.md) · [Lean certificate](CylinderPacking/EightWitness.lean)

## Definitions

A normalized axis is a line $p+\mathbb Rv$ with a unit foot $p$ perpendicular
to its unit direction $v$. Dilation by $1+r$ puts the axis at distance
$1+r$ from the center. To keep the cylinders' interiors disjoint, each pair
of normalized axes must have clearance at least $2r/(1+r)$.

```lean
def Radii (n : ℕ) : Set ℝ := {r | 0 ≤ r ∧ HasClearance n (2 * r / (1 + r))}
def R (n : ℕ) : ℝ := sSup (Radii n)
```

[Shared definitions](CylinderPacking/Defs.lean) · [Euclidean distance equivalence](CylinderPacking/Asymptotic.lean)

## Results

Put $\beta=\log(14)/\log(91)$, $q_*=21/(21+5\beta)$, and $D=\log(91\cdot14^5)/\log 5$.
The power bounds hold for all sufficiently large $n$ with a positive constant.
The declarations below are in the namespace `CylinderPacking.Palomar`.
[Challenge](Palomar/Challenge.lean) · [Solution](Palomar/Solution.lean) · [Statement alignment](docs/results.md)

| Declaration | Statement |
| --- | --- |
| `fixed_depth` | For each $L\ge1$, $R_n\gg_L n^{-q_L}$, with $q_L=21/(21+5\beta(1-5^{-L}))$. |
| `above_endpoint` | For each $q>q_*$, $R_n\gg_q n^{-q}$. |
| `rational_exponent` | $R_n\gg n^{-22/25}$. |
| `endpoint_with_log` | $R_n\gg n^{-q_*}(\log n)^{-Dq_*}$. |
| `scaled_radius_diverges` | $nR_n\to+\infty$. |
| `eight_radius` | $R_8>70667445568/10^{11}$. |

## Proof outline

Give all directions the same inclination. At the chosen inclination, the
fifth-order term in the phase relating two axes vanishes. The cubic term
governs the minimum separation, with an error of seventh order. Lewko's
residues modulo $91$ keep height-index differences away from cubes of
longitude-index differences. This creates a positive separation at each scale.

When two axes first differ at some scale, the separation from that scale
dominates the perturbations at every smaller scale. Counting the resulting
configurations gives the fixed-depth bounds. Choosing the scales backwards
from the final scale gives a lower bound at $q_*$ with an explicit logarithmic
loss. The eight-cylinder witness uses the orbits of rational frames under
$(x,y,z)\mapsto(-y,x,-z)$.

| Stage | Lean |
| --- | --- |
| Angular separation and the seventh-order phase estimate | [Asymptotic](CylinderPacking/Asymptotic.lean) |
| Avoiding cube differences | [CubeDigits](CylinderPacking/CubeDigits.lean) |
| Nested separation, counting, and interpolation | [Multiscale](CylinderPacking/Multiscale.lean), [Iteration](CylinderPacking/Iteration.lean) |
| Backward schedules and the logarithmic endpoint | [Endpoint](CylinderPacking/Endpoint.lean) |
| Exact quaternion witness | [EightWitness](CylinderPacking/EightWitness.lean) |

## Prior work

The parallel ring has radius $\sin(\pi/n)/(1-\sin(\pi/n))$. The manuscript
shows that this is the optimum among packings with coplanar directions
and describes the equality cases. Glazyrin records the general upper
bound $R_n=O(n^{-2/3})$. The sharp asymptotic order, the exact value of
$R_8$, and insertion of a ninth cylinder at the eight-ring radius remain
open. [Coplanar proof](research/eight-cylinder-expansion/README.md#exact-optimum-for-coplanar-directions) · [Glazyrin, §1](https://arxiv.org/html/2611.00251v1#S1) · [Insertion questions](https://arxiv.org/html/2610.13972v2#S13)

## Verification

Lean and Mathlib are pinned at `v4.36.0`. The axiom audit covers the library and
Solution. Comparator matches the independent Challenge to the Solution and
checks the Solution proofs with Lean and NanoDa. [Verification guide](docs/verification.md)

```sh
lake exe cache get
lake build
lake env lean scripts/Audit.lean
python3 scripts/sync_challenge_defs.py --check
lake env lake comparator --config=Palomar/comparator.json
```

[Comparator configuration](Palomar/comparator.json) · [Palomar metadata](Palomar/formalization.yaml)

## Layout

[CylinderPacking.lean](CylinderPacking.lean) exports the proof library.

```text
CylinderPacking/  Tangent-axis geometry, digit constructions, and exact witness
Palomar/          Challenge, Solution, Comparator configuration, and metadata
docs/figures/     Packing illustration and its generator
docs/paper/       Manuscript PDF and LaTeX source
scripts/          Axiom audit and definition synchronization
```

[Repository guide](docs/layout.md) · [Nine-cylinder research roadmap](ROADMAP.md)

## Credits

The-Anh Vu-Le maintains the repository. The modular construction uses
Lewko's cube-avoiding alphabet. [Credits](docs/CREDITS.md)

## License

[Apache-2.0](LICENSE)
