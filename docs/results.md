# Results and formal coverage

Let $R_n$ be the supremum of common radii for $n$ infinite circular cylinders
tangent to the unit ball with disjoint interiors. In Lean, a radius $r\ge0$
is feasible if there is a normalized tangent-axis family with clearance
$2r/(1+r)$. The compact coordinate formula uses the dot product to express
squared Euclidean distances. [Definitions](../CylinderPacking/Defs.lean) ·
[Euclidean distance equivalence](../CylinderPacking/Asymptotic.lean)

## Statements

The theorem numbers refer to the [manuscript](paper/main.pdf). The compared
statements are in the [Challenge](../Palomar/Challenge.lean) in the namespace
`CylinderPacking.Palomar`.

| Manuscript | Challenge | Library |
| --- | --- | --- |
| Theorem 1, fixed-depth exponents | `fixed_depth` | `Asymptotic.Multiscale.nested_radius` |
| Corollary 2, exponents above the limit | `above_endpoint` | `Asymptotic.Multiscale.all_exponents` |
| Corollary 2, the exponent $22/25$ | `rational_exponent` | `Asymptotic.Multiscale.radius_twenty_two_twenty_fifths` |
| Corollary 2, divergence of $nR_n$ | `scaled_radius_diverges` | `Asymptotic.problem_13_3` |
| Theorem 3, endpoint with logarithmic loss | `endpoint_with_log` | `Asymptotic.Multiscale.radius_endpoint_with_log` |
| Theorem 4, exact eight-cylinder lower bound | `eight_radius` | `EightWitness.eight_radius` |

The library declarations are under `CylinderPacking`. [Solution](../Palomar/Solution.lean) · [Metadata](../Palomar/formalization.yaml)

## Supporting results

- The phase estimate and its projection lower bound apply to pairs of parallel
  directions as well as pairs at distinct longitudes. [Angular estimate](../CylinderPacking/Asymptotic.lean)
- The residue condition uses finite kernel decision at modulus $91$. The digit
  lemma extends it to cube differences across arbitrary blocks. [Digits](../CylinderPacking/CubeDigits.lean)
- The nested clearance proof works for any growing scale schedule satisfying
  $k_{\ell+1}\ge 5k_\ell+1$. Backward schedules give the endpoint count at each
  final scale. [Nested clearance](../CylinderPacking/Multiscale.lean) · [Endpoint schedules](../CylinderPacking/Endpoint.lean)
- The rational witness uses the squared cross-product projection and verifies
  each pair by finite kernel decision. [Eight-cylinder proof](../CylinderPacking/EightWitness.lean)

The logarithmic lower bound follows in Lean from the one-scale construction.
The triangle-free graph proof of that bound and the coplanar-direction optimum
with its equality cases have proofs in prose. [Lean corollary](../CylinderPacking/Iteration.lean) ·
[Graph proof](../research/asymptotic/logarithmic-proof.md) ·
[Coplanar proof](../research/eight-cylinder-expansion/README.md#exact-optimum-for-coplanar-directions)
