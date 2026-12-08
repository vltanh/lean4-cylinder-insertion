# Verification

## Lean

Run the checks from the repository root. The toolchain and Mathlib release
are `v4.36.0`.

| Command | Check |
| --- | --- |
| `lake exe cache get` | Fetch the pinned Mathlib build cache. |
| `lake build` | Compile the library, its root import, and the Palomar modules. |
| `lake env lean scripts/Audit.lean` | Audit all library and Solution declarations for dependencies on axioms outside Lean's standard logic. |
| `python3 scripts/sync_challenge_defs.py --check` | Check that the independent Challenge uses the shared definition block. |
| `lake env lake comparator --config=Palomar/comparator.json` | Match the Challenge and Solution and replay the Solution with Lean and NanoDa. |

The permitted axioms are `propext`, `Classical.choice`, and `Quot.sound`.
The Mathlib-only Challenge uses `sorry` to present the comparison targets.
The Solution export also passes con-ron's verified replay with the
`v4.37.0-rc2` checker pinned by Palomar for this source toolchain.
[Challenge](../Palomar/Challenge.lean) · [Solution](../Palomar/Solution.lean) · [Audit](../scripts/Audit.lean)

## Exact replays and figures

```sh
python3 research/asymptotic/verify.py
python3 research/eight-cylinder-expansion/verify_eight.py
```

The first checker verifies the modular alphabet, coefficient arithmetic,
exponent comparisons, and scale identities. The second recomputes the
quaternion frames and squared distances using Python fractions. The
[figure generator](figures/cylinder-packings.py) uses the certified frame
coordinates with NumPy and Matplotlib to draw the illustrated packing.

## Palomar

| Field | Value |
| --- | --- |
| Project root | `.` |
| Comparator configuration | [Palomar/comparator.json](../Palomar/comparator.json) |
| Formalization metadata | [Palomar/formalization.yaml](../Palomar/formalization.yaml) |
| Statement module | `Palomar.Challenge` |
| Proof module | `Palomar.Solution` |

The hosted preflight fetches a public GitHub commit. [Preflight workflow](../.github/workflows/palomar_preflight.yml) ·
[Palomar requirements](https://submit.palomar-registry.org/)
