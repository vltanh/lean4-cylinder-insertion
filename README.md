# Power-law lower bounds for cylinders tangent to a sphere, in Lean 4

[![Lean Action CI](https://github.com/vltanh/lean4-cylinder-insertion/actions/workflows/lean_action_ci.yml/badge.svg?branch=main)](https://github.com/vltanh/lean4-cylinder-insertion/actions/workflows/lean_action_ci.yml?query=branch%3Amain)

[Manuscript](docs/paper/main.pdf) · [Lean statements](docs/results.md) · [Verification](#verification) · [Repository layout](#repository-layout)

## The problem

Surround a unit ball with $n$ equal infinite circular cylinders that touch
the ball and have pairwise disjoint interiors. The parallel ring has a
common radius of about $\pi/n$. Let $R_n$ be the supremal common radius
when the cylinders may be rearranged freely. Matić, Radoičić and Spomer
ask how much the rearrangement can gain as $n$ grows. [Problem 13.3](https://arxiv.org/html/2610.13972v2#S13)

## Results

### Asymptotic lower bound

A nested packing gives **$R_n\gg n^{-22/25}$**, so $nR_n$ tends to infinity.
The construction gives $R_n\gg_q n^{-q}$ for every $q>q_*$ and reaches
the exponent $q_*$ with an explicit logarithmic loss:

$$
q_*=\frac{21}{21+5\log(14)/\log(91)},\qquad
R_n\gg n^{-q_*}(\log n)^{-Dq_*},
\qquad D=\frac{\log(91\cdot14^5)}{\log 5}.
$$

The sharp asymptotic order remains open. The general upper bound is
$R_n=O(n^{-2/3})$. [Multiscale proof](docs/research/asymptotic/multiscale.md) ·
[Glazyrin, §1](https://arxiv.org/html/2611.00251v1#S1)

### Eight-cylinder packing

Rational quaternion coordinates give **$R_8>0.70667445568$**. The regular
eight-ring has radius about $0.61991$ and is optimal among packings with
coplanar directions. The exact value of $R_8$ and the feasibility of
inserting a ninth cylinder at the ring radius remain open. [Witness and coplanar proof](docs/research/eight-cylinder-expansion/README.md)

![The parallel ring and the tilted quaternion packing of eight cylinders around the same unit ball, with common radii of about 0.61991 and above 0.70667445568.](docs/figures/cylinder-packings.png)

*The illustration shows translucent segments of the infinite cylinders.
Blue and orange identify the quaternion orbits in the packing on the right.*

## Lean formalization

A normalized axis $p+\mathbb Rv$ has a unit foot $p$ perpendicular to its
unit direction $v$. Dilation by $1+r$ turns normalized clearance $2r/(1+r)$
into physical clearance $2r$ for cylinders of radius $r$. [Shared definitions](CylinderPacking/Defs.lean)

| Proof step | Lean |
| --- | --- |
| Bound the distance between axes at a common inclination. The fifth-order term of the phase vanishes at the chosen inclination. | [Angular estimate](CylinderPacking/Asymptotic.lean) |
| Use Lewko's residues modulo $91$ to avoid cube differences between height indices. | [Digit construction](CylinderPacking/CubeDigits.lean) |
| Bound the tails by the clearance at the first differing scale. Count the axes and interpolate the bounds. | [Nested clearance](CylinderPacking/Multiscale.lean), [interpolation](CylinderPacking/Iteration.lean) |
| Choose a scale schedule backwards from each final scale to obtain the endpoint estimate. | [Endpoint](CylinderPacking/Endpoint.lean) |
| Check the rational quaternion frames and their pairwise distances. | [Eight-cylinder witness](CylinderPacking/EightWitness.lean) |

[Statement and proof correspondence](docs/results.md) · [Challenge](Palomar/Challenge.lean) · [Solution](Palomar/Solution.lean)

## Verification

### Lean and Palomar

Lean and Mathlib use `v4.36.0`. The audit checks the library and Solution
against Lean's standard axioms. Comparator matches the Challenge and
Solution and checks the exported proofs. [Verification guide](docs/verification.md)

```sh
lake exe cache get
lake build
lake env lean scripts/Audit.lean
python3 scripts/sync_challenge_defs.py --check
lake env lake comparator --config=Palomar/comparator.json
```

[Comparator configuration](Palomar/comparator.json) · [Palomar metadata](Palomar/formalization.yaml)

### Exact certificates

Run these checks with Python 3 from the repository root. The asymptotic
checker tests the residue alphabet and scale identities. The witness
checker reconstructs the quaternion frames and compares distances with exact
rational arithmetic.

```sh
python3 scripts/verify_asymptotic.py
python3 scripts/verify_eight.py
```

## Repository layout

| Path | Contents |
| --- | --- |
| [CylinderPacking.lean](CylinderPacking.lean) and [CylinderPacking/](CylinderPacking/) | Library entry point and mathematical proofs |
| [Palomar/](Palomar/) | Challenge, Solution, Comparator, and metadata |
| [scripts/](scripts/) | Certificate replays, axiom audit, and definition synchronization |
| [docs/paper/](docs/paper/) and [docs/figures/](docs/figures/) | Manuscript, LaTeX source, and packing illustration |
| [docs/research/](docs/research/) and [docs/insertion/](docs/insertion/) | Supplementary proofs and the nine-cylinder research checkpoint |

[Repository guide](docs/layout.md) · [Insertion roadmap](docs/insertion/ROADMAP.md) · [Credits](docs/CREDITS.md) · [Apache-2.0 license](LICENSE)
