# Exact interval search for cylinder insertion

An insertion into the octagonal ring is equivalent to nine tangent axes of
the unit sphere with all distances at least \(\sqrt{2-\sqrt2}\). A common
rotation anchors one axis. The search covers every possible remaining axis
by closed quaternion boxes, with proof records for anchor pruning, single
occupancy, and conflicts between boxes or box products. A checked upper
bound below eight on the remaining clique size excludes insertion. The
[coverage argument](PLAN.md) includes parallel axes and equality.

The toy exclusion replays through both the clique and SAT backends. The
nine-axis searches at \(153/200\) and at the octagonal clearance are unresolved.
Lean checks quaternion chart coverage, denominator clearing, clique
assignment, the sequential counter recurrence, Bernstein coefficient
bounds, and the feasible regular octagon at the target threshold.
[Lean modules](../../CylinderInsertion)
The geometry archive is replayed by the Python checker. [Pilot measurements](benchmarks/2026-12-06.json)

## Reproduce the toy exclusion

Run from the repository root with Python 3.9 or newer. Use a scratch
directory for the certificates and checkpoints.

```sh
proof_dir="$HOME/.local/state/agent-scratch/cylinder-interval"
mkdir -p "$proof_dir"
python3 -m unittest discover -s research/interval-sat
python3 research/interval-sat/discover.py 19/10 --axes 3 \
    --rounds 2000 --fair-every 5000 --output "$proof_dir/toy.json"
python3 research/interval-sat/checker.py "$proof_dir/toy.json"
```

The SAT export recreates every clause from the checked geometry archive.
Leaf literals refer to selected axes. A selected leaf forces each ancestor
used in a conflict to be occupied. The prefix counter enforces the required
number of distinct selected leaves. For nested conflict boxes the clause
encoding allows one selected descendant, forbids simultaneous selections
inside and outside the smaller box, and enforces single occupancy inside it.
The counter's auxiliary variable for prefix
\(i\) and requirement \(j\) is equivalent to
\(s_{i-1,j}\lor(x_i\land s_{i-1,j-1})\). This recurrence characterizes
the cardinality constraint by induction on the prefix.

```sh
python3 research/interval-sat/sat.py "$proof_dir/toy.json" \
    --dimacs "$proof_dir/toy.cnf" --variables "$proof_dir/toy-vars.json"
cadical --plain --no-factor --lrat --no-binary "$proof_dir/toy.cnf" "$proof_dir/toy.lrat"
python3 research/interval-sat/sat.py "$proof_dir/toy.json" --check-lrup "$proof_dir/toy.lrat"
lean --run research/interval-sat/CheckLRAT.lean "$proof_dir/toy.cnf" "$proof_dir/toy.lrat"
```

CaDiCaL reports UNSAT with exit code 20. The proof discovery commands use
[CaDiCaL 3.1.0](https://github.com/arminbiere/cadical/tree/6b3d70b9ce00ecbce3f829bab76d185f0e92618c).
The positive LRAT hints used by the Python checker specify a unit propagation
derivation ending in contradiction. Lean's LRAT checker supports general
LRAT proofs and supplies a soundness theorem for the CNF it checks.

## Run or resume an anchored search

```sh
python3 research/interval-sat/discover.py 153/200 --axis-reversal \
    --rounds 3500 --fair-every 1200 --probe 80 --triple-depth 3 \
    --progress 700 --checkpoint "$proof_dir/clearance.json"
python3 research/interval-sat/checker.py "$proof_dir/clearance.json" --geometry-only
python3 research/interval-sat/discover.py --resume "$proof_dir/clearance.json" \
    --uniform --rounds 10000 --probe 120 --triple-depth 4 \
    --checkpoint "$proof_dir/uniform.json" --output "$proof_dir/proof.json"
```

Use `octagon` for exact comparisons at the algebraic threshold.
`--distinct-directions` restricts a rational-threshold search to pairwise
nonparallel axes. It requires a strict gap below the octagonal clearance.
At such a threshold, a common small twist of the directions preserves the
feet and carries any packing at the octagonal clearance to a packing with
distinct directions. The checkpoint records the restriction for each
replay backend. [Lean reduction](../../CylinderInsertion/ExactModel.lean)

`--uniform`
exhausts successive fixed meshes. It refines the shallowest mesh level
only when an entire candidate survives the configured tests. At a fixed
mesh each certified rejection removes a candidate, so each pass requests
refinement or proves the clique bound after finitely many rejections. `--probe` tests
ancestor boxes around a selected candidate. `--triple-depth` and
`--subdivide` bound the sizes of product refinements attempted by discovery.
`--axis-reversal` identifies the two orientations of each line. Its closed
chart maps preserve the foot and negate the direction.

`--near-direction` places the anchor at an endpoint of a pair with
\(|u_i\cdot u_j|>39/50\). The pinned rotation-kernel certificate
guarantees such a pair for nine axes at clearance at least \(153/200\).
The search requires some selected leaf to permit the other endpoint.
Replay checks the direction predicate on every leaf and validates the
same requirement in clique, shard, and SAT proofs. Shards partition by
the first selected leaf that can supply the close direction pair.
[Direction bound](../rotation-kernel/proof.md)

`--canonical-pivot` fixes the signs of the close pair's relative
quaternion. Orient the directions to have positive dot product. A
diagonal isometry fixing the anchor line can flip any even subset of
the three imaginary signs in the relative quaternion. Exchanging the
anchor and pivot conjugates the quaternion and flips all three. The
projective sign sets the scalar coordinate nonnegative, and the other
operations make the imaginary coordinates nonnegative. Zero
coordinates are allowed. The verifier applies this restriction to the
required pivot clause while covering the full domain for other axes.
[Lean symmetry proof](../../CylinderInsertion/CanonicalPivot.lean)

For a nonnegative quaternion \((a,b,c,d)\), a direction dot product
strictly above \(1/3\) gives \(a^2+d^2>2(b^2+c^2)\), so a dominant
coordinate is \(a\) or \(d\). The first case uses chart 0. The second
uses chart 3 or its orientation-reversed representative in chart 1,
whose normalized coordinates have \(a\ge0,\ c\le0,\ d\le0\). The
checker intersects each eligible box with its closed sign ranges
before bounding the direction dot product.

`--maximum-pivot` chooses the anchor and pivot from a pair attaining
the largest absolute direction dot product. Such a pair exists in any
packing and meets the certified close-pair cutoff. The same canonical
symmetry preserves every absolute direction dot product. For a marked
pivot, replay rejects a product when another pair's lower bound
strictly exceeds the upper bound for the anchor and pivot. Bounds use
the relative quaternion formula
\((a^2+d^2-b^2-c^2)/(a^2+b^2+c^2+d^2)\). Ties remain eligible.

The SAT encoding requires at least one chosen pivot, with a separate
literal for that role. A maximum-pivot conflict may exclude an axis
from the role while leaving it selectable as an ordinary axis. A
shard fixes the marked pivot and retains every other leaf that can
join it. Clique and shard replay check the same conditional exclusions.

`--reflect-conflicts` reuses a checked pair or product exclusion under
the diagonal isometries fixing the anchor. A reflected exclusion enters
the graph when its boxes have matching nodes in the current cover.
Replay regenerates these exclusions from the saved proofs, including
when it exports clauses for SAT or checks a shard.

`--clip` trims a chart box at its faces before testing an anchored pair
or product. The checker repeats each dyadic trim and requires that the
removed slab fail clearance against the anchor. Any axis clearing the
anchor lies in the closed subbox used for the subsequent conflict bound.

`--joint-clip` trims each box of an unresolved candidate against the
anchor and the other candidate boxes. Every removed slab has a checked
conflict with an entire box from the same product. A strict conflict
after clipping excludes the original product. Discovery retries the cut
on subsets and ancestor boxes so the certificate can exclude other
candidates that meet the same product.

`--cone` bounds relative rotations by their projective angular distance
from the box centers. For each feasible skew rotation, the relative
quaternion belongs to a product of planar angular sectors obtained by
partitioning \(d^2/(a^2+d^2)\) in the relative quaternion coordinates
\((a,b,c,d)\). The checker bounds its Euclidean distance to every
such product and to the two feasible parallel sectors. The square-root
operations use directed rational bounds. [Cone calculation](cone.py)

With [PySAT](https://pysathq.github.io/docs/html/api/solvers.html) installed,
`--sat` asks incremental CaDiCaL for candidate cliques and adds clauses as
the search certifies them. After `solver_reported_unsat`, export the
checkpoint with `sat.py` and verify an LRAT proof against its regenerated
CNF. `--checkpoint-every` writes numbered snapshots during a longer run.

A checkpoint contains the exact cover, checked exclusions, and a candidate
tuple. The tuple can supply starting boxes for `fit_candidate.py`, which
uses SciPy and NumPy to search for a rational packing. A proposed packing's
clearance comes from exact rational evaluation of its axes. For a global
exclusion use `--octagon-insertion` with the corresponding clique, SAT,
or shard replay. For a nine-axis witness run `checker.py witness.json --witness`.

The chart IDs begin with the selected coordinate's index and extend by
binary child choices. Every split covers both closed halves. The checker
regenerates the boxes from these choices and replays the pair proofs
or conditional joint product proofs from their rational inputs. A shard
covers a contiguous range in the sorted leaf order through the first
selected leaf. `shards.py --check` requires complete range coverage and
the same geometry digest for every shard.

## Geometric cuts on products

`--dual` proposes nonnegative weights for the signed common-normal
clearance inequalities. Replay uses a sign only if the boxes force it or
the opposite sign would violate the clearance. The weighted left side is
bounded below by the threshold times the sum of weighted normal lengths.
On the right, the weighted vector at each foot is bounded using the unit
disk, the Cartesian foot enclosure, and a midpoint displacement ball.
All norms are enclosed with rational bounds. [Weighted projection argument](../packing-witness/dual.md)

`--transport` applies to a full nine-axis product at clearance at least
\(153/200\). Orient all directions toward a certified pole and transport
their moments to its tangent plane. A cyclic gap is at most \(2\pi/9\),
so the chord across that gap is less than \(137/200\). Indeed
\(\pi<22/7\), and the Taylor upper bound \(x-x^3/6+x^5/120\) for
\(\sin x\) is increasing on \([0,22/63]\) and gives the stated chord
bound. If each triangle's area \(E\) satisfies
\(2\sin(|E|/2)\le2/25\), holonomy adds at most \(2/25\) to the
chord across the shortest gap. The tangent-plane clearance inequality
then gives a strict violation. The general replay bounds the term by
\(2|\tan(E/2)|\). In the cap case every oriented direction height is at
least \(12/13\), and the spherical cap formula bounds \(\sin(|E|/2)\)
directly by \(1/25\).
[Spherical transport proof](../../classification/geometry/transport/spherical_transport.md)

`--hall` checks the necessary perfect matching between nine original axes
and their central inversions. An edge can be removed only when a rational
lower bound gives reflected clearance at least \(3/4\), even in parallel
cases. A cut certifies a set of original axes with fewer possible image
neighbors. Replay pins and checks the unrestricted ten-axis certificate
at \(3/4\) using NumPy and SymPy. [Matching argument](../four-antipodal/proof.md#matching-at-the-same-clearance)

`--inverse-four` excludes a subset when its axes have distinct directions
and all reflected pair distances are at least \(3/4\). Replay tests the
direction condition by interval bounds or the distinct-direction search
hypothesis. Replay pins and checks the circuit and kernel inputs using
libz3, NumPy and SymPy. [Four-antipodal obstruction](../four-antipodal/proof.md)
