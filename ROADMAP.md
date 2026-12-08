# Roadmap to mathematical closure

**Status: Partial.** Baseline: local source commit ce912f9109da7e102ef6c5e5450994ab5226ca81; GitHub checkpoint 5654739e02d18dbad1e9c576b5ce7a3e0ac6c9ff. This is a research plan, not a claim that the remaining cases are already decidable at practical cost.

## 0. Final theorem and current census

Let n congruent infinite circular cylinders tangent to a unit ball form the regular parallel ring, with radius
\[
r_n=\frac{\sin(\pi/n)}{1-\sin(\pi/n)}.
\]
Can an (n+1)st cylinder of the same radius be accommodated by rearranging all cylinders? Matić–Radoičić–Spomer, [arXiv:2610.13972v2](https://arxiv.org/abs/2610.13972v2), establish impossibility for 3 <= n <= 7 and possibility for n >= 9. Our sole missing ring size is n=8. The intended theorem is that nine normalized tangent lines with pairwise separation at least d = 2 sin(pi/8) = sqrt(2-sqrt(2)) do not exist; an exact feasible witness would instead disprove this conjecture and settle the insertion classification in the other direction.

Do not seek the exact maximum nine-cylinder radius unless a method also decides the threshold. Contact at equality is permitted. The claim covers all arrangements, not only deformations of the regular ring.

| Parallel multiplicities | Cells | Open in the original ledger | Open in PR #4 |
| --- | ---: | ---: | ---: |
| At least one multiplicity of three or more (25 partitions) | 25,600 | 0 | 0 |
| 2+2+2+2+1 | 1,024 | 0 | 0 |
| 2+2+2+1+1+1 | 1,024 | 953 | 0 |
| 2+2+1+1+1+1+1 | 1,024 | 1,008 | 945 |
| 2+1+1+1+1+1+1+1 | 1,024 | 1,018 | 1,017 |
| 1+1+1+1+1+1+1+1+1 | 1,024 | 1,018 | 1,018 |
| **Total** | **30,720** | **3,997** | **2,980** |

The historical column comes from the [original ledger snapshot](checkpoint/ledger_snapshot.json). The current primary counts come from [PR #4 at its checked revision](https://github.com/vltanh/lean4-cylinder-insertion/tree/08197a02ce7462d86fb8f9ef2cba13d53373a5cc). Its three-parallel-pair row is now complete. The generic reduction on this branch leaves the 1,018 classes in the all-singleton row. Within those classes, the [angular certificates](research/generic-nine/chamber-certificate/full-orders.md) exclude 1,952 archived determinant orders. The [import status](IMPORT_STATUS.md) and [transfer notes](checkpoint/TRANSFER.md) describe the original proof bundle.

## 1. Restore and audit the baseline (gate A)

This is a correctness and reproducibility prerequisite, not new case closure.

- Import all necessary original proofs, certificates, scripts and data from the saved bundle. Prefer a verified full Git import; until possible, use the connector to import original blobs and compare their SHA IDs. Keep a manifest of missing dependencies and original object hashes.
- Preserve the baseline ledger, canonical bit order and sign IDs; do not silently renumber them. Regenerate 30 integer partitions and 1,024 canonical Eulerian graphs from independent enumeration. Verify 2,038 switching classes and 10 fixed under complement. Check the completeness of grouping representatives using each sign graph's automorphism group.
- Audit [the exact finite reduction](checkpoint/closure.md), especially oriented signs for parallel groups, simultaneous twists, reflection, and equality. Confirm that a reported cell exclusion really covers every admissible relative placement of the parallel groups, not just a representative realization.
- Reproduce the exclusions for all >=3 multiplicities, four doublets, symmetry, six coplanar directions, and homogeneous chirality. Then replay the 27 newest case decisions, including rook graph 46. Re-run rational/interval checking, not just comparison of output tables. Check trigonometric remainder bounds, integer overflow, closed child-box coverage, and symmetry reductions; compile integer code with undefined-behavior sanitizers where appropriate.
- Independently validate all previously recorded feasible subconfiguration witnesses. These are regression tests: a purported necessary-condition generator must not reject a genuine witness.
- Separate recorded decisions from validated decisions: open, excluded_pending_replay, excluded_verified, feasible_verified. Solver timeout, sampled failure, or a floating optimization output is never an exclusion. If an audit fails, reopen the affected cells and every dependent cell.

**Exit A:** complete dependency manifest; every baseline exclusion either reproducibly verified or explicitly reopened. The baseline is immutable, with a derived live ledger. The 3,997 count may increase if an old proof fails audit.

## 2. Establish two complementary exhaustive formulations (gate B)

### 2.1 Exact global polynomial model (reference oracle)

For i=1,...,9 choose unit p_i and u_i with p_i·u_i=0, and L_i=p_i+R u_i. With q=2-sqrt(2), let B_ij=(p_i-p_j)·(u_i×u_j). Feasibility is exactly
\[
\|p_i\|^2=\|u_i\|^2=1,\quad p_i\cdot u_i=0,\qquad
B_{ij}^2\ge q(1-(u_i\cdot u_j)^2),\quad \|p_i-p_j\|^2\ge q.
\]
For nonparallel lines the first inequality is the distance formula and implies the chord inequality. For parallel lines it is vacuous, and the chord inequality is the correct distance. Encode sqrt(2) by a positive algebraic variable satisfying s^2=2 or use exact arithmetic in Q(sqrt(2)). Fix the first frame by an orthogonal transformation, keeping track of orientation and reflection. This gives 24 continuous degrees of freedom before extra equalities. Each prescribed parallel pair removes two direction degrees of freedom, giving 18,20,22,24 for three, two, one, zero pairs respectively (on the exact multiplicity strata).

Use this model as the authoritative specification, including singular parallel limits. A complete real-algebraic decision procedure exists in principle, but a large CAD or generic nonlinear SMT job alone is unlikely to be practical. No decision is claimed merely by formulating it.

### 2.2 Robust generic-direction shortcut (high priority)

Work also at the rational clearance delta=153/200, strictly less than d. If there were a packing at d, perturb the normalized tangent frames so every pair of directions is distinct and every direction triple is independent while all distances remain > delta. For initially skew pairs this is continuity. For initially parallel pairs first use the common-class twist u_i(t)=cos(t)u+sin(t)(p_i×u) with cooriented u_i and fixed feet; the common-normal distance tends to the original chord. Then take a sufficiently small generic perturbation of the resulting skew frames. Finitely many constraints allow one common perturbation size.

Consequently, a proof excluding all 1,024 generic sign classes at delta proves the full d-target, including all parallel and coplanar boundary cases. Any rational delta<d can be used; this one matches the existing rook-graph auxiliary threshold. This is a second exhaustive route, not a claim that the prior exact-d exclusions automatically hold at delta. Revalidate each certificate at the auxiliary threshold before using it. If a relaxed threshold admits a witness below d, move delta closer to d or use the exact-d route. The true target remains d.

The exact feasible set is compact: unit frames live in a compact product, and the pair inequalities in 2.1 are closed. Thus if no packing at d exists, the maximum clearance is strictly below d and some rational delta<d also excludes every configuration. This is an existence argument for a margin, not a practical bound on it.

**Exit B:** written and independently checked equivalence of the exact model and the stated perturbation implication; test cases for skew, parallel, equality and near-parallel axes. Track threshold and exact-vs-robust coverage separately.

## 3. Shared combinatorial elimination (gate C)

A principal cell is (multiplicity partition, chirality ID). Refine it into assignments of parallel classes to labels, direction-incidence types, and determinant signs. Quotient only by proved group actions. For distinct directions in general position there are 84 triple determinants; their signs form a rank-three chirotope and obey Grassmann–Plücker sign constraints. For exact strata allow zero determinants, or use a proved perturbation to a lower threshold. The sign axioms are necessary, not sufficient for realizability.

### C1. Reusable SAT + exact LP database

- Implement a single common orientation/chirality/sign-constraint generator. Cache induced subproblems on 4–8 axes by canonical label and threshold. Use rational LP contradictions (Farkas multipliers) to learn forbidden restrictions; include all valid relabelings, switches, and reflections. Generate higher-support clauses from unsat cores instead of expanding every subproblem independently.
- Start by reproducing the rook graph (class 46). Its documented test uses 8,100 smaller-support clauses and 62,496 six-direction clauses and was reported UNSAT even without symmetry breaking. Import the missing replay and clause dependencies and independently verify the result. Then run the same pipeline on every open class.
- Export CNF and a checkable SAT proof (LRAT or equivalent) for each unsatisfiable cell. Independently check the formula translation and all geometric clauses. SAT of a relaxation is only a surviving case.
- Use the reported strict eight-axis witnesses and five edge-minimal nine-axis relaxations as tests. In particular class 874 has a determinant word surviving even all eight-axis angular restrictions and the coarse nine-axis linear relaxation; do not expect further local sign enumeration alone to close it. A full nine-axis metric test is required.

### C2. Exact direction-incidence and parallel grouping

- Three doublets: enumerate the 17 reported incidence types of the six distinct directions after checking their census. The three doublet directions must span R^3 (six-coplanar exclusion). Work in the basis of those directions, with its 3x3 positive-definite Gram matrix. Keep other coplanar triples rather than assuming generic directions at d.
- Two and one doublet: build equivalent grouping catalogs, exploiting shared angular inequalities and the existing exact doublet sectors. For every parallel class cover both split and unsplit outsider projections and the limiting equalities; retain all angular endpoint placements not excluded by a theorem.
- All skew: use the robust model and chirotope symmetry, or exact zero-inclusive incidence types. Do not exclude a geometrically asymmetric arrangement merely because its sign graph has automorphisms.
- Store canonical child identifiers and a mechanically checked parent-to-children coverage mapping. Splitting a cell never counts as resolving it.

**Exit C:** one reusable SAT/LP checker and complete generated work queues, with each rejected principal cell backed by explicit coverage and certified child exclusions. Pilot class 46 and difficult class 874; then use the identical engine across all remaining cells. No numeric target reduction is assumed.

## 4. Quantitative metric elimination — the main new research task (gate D)

Existing coarse angular constraints omit actual sine-projection comparisons. Introduce a shared direction-only necessary condition that retains the metric.

For fixed pairwise nonparallel unit directions, set n_ij=(u_i×u_j)/||u_i×u_j|| for i<j, and let epsilon_ij be the selected sign. A feasible set of feet must satisfy
\[
\epsilon_{ij}(p_i-p_j)\cdot n_{ij}\ge\delta,\qquad
p_i\perp u_i,\quad \|p_i\|=1.
\]
Use delta=d for the exact route and the lower rational threshold for the robust route. Relax each foot to the unit disk in its transverse plane. This is a second-order cone feasibility problem for fixed directions.

For nonnegative weights w_ij, define a_i to be the sum of incident signed weighted normals, adding epsilon_ij w_ij n_ij at the first endpoint and subtracting it at the other. Every feasible packing then satisfies
\[
\delta\sum_{i<j}w_{ij}\le \sum_i p_i\cdot a_i\le\sum_i\|a_i\|.
\]
The second inequality follows from the unit norm of each foot (each a_i is perpendicular to u_i). Thus a strict reverse inequality certifies infeasibility for these directions. This lemma is an elementary consequence of summing the signed projection constraints. It is valid for the disk relaxation too. A feasible disk relaxation is not a cylinder packing.

### D1. Extend this certificate to direction boxes

- Normalize and cover direction parameters with rational boxes in suitable spherical/projective charts or Gram variables. Use certified enclosures for normals and their denominator whenever the cross product is separated from zero. Near parallel directions use the exact polynomial model or closed auxiliary unit normals, rather than divide an interval containing zero.
- Find useful nonnegative weights numerically, then rationalize them and verify the inequality over the entire box using exact interval norms, rational upper bounds or algebraic comparisons. Keep strict slack. A failed bound is not a feasible witness.
- Tighten disk relaxations using known foot-angle arcs: replace ||a_i|| by a certified upper bound on max_{p in allowed arc} p·a_i. For uncertain direction charts, bound this support uniformly. Split foot arcs only when the disk-level obstruction fails.
- For the three-doublet row couple the common directions and include chord separation of the two feet, using their angular intervals. Reuse the same geometric conflict graph and clique pruning in the existing six-coplanar proof.
- Add Gram consistency: U^T U is PSD of rank at most 3, with unit diagonal and compatible minor signs. Use mixed U/P Gram constraints where helpful; all relaxed rank or quadratic constraints must be stated as necessary. Use exact rank-minor or interval tests to remove false Gram realizations.
- Where linear and conic certificates do not suffice, introduce rigorous sine bounds on subdivided angles, interval Newton/contractors, or exact rational SOS/Positivstellensatz certificates on bounded boxes. Numerical SDP/SMT output must be checked by exact arithmetic; no generic solver verdict is treated as a proof without independent certificate or exact replay.

### D2. Global fallback with finite box certificates

Use closed parameter boxes covering normalized frames; an actual pair of affine parameters s,t for which ||p_i+s u_i-p_j-t u_j||<d proves a conflict when the strict bound holds over the entire box. The parameters can be chosen rational by continuity. This test works even for parallel axes and avoids division by cross products. If the exact global feasible set is empty, each point of the compact parameter space has such a strict conflicting-pair neighborhood, so a finite subcover exists. An adaptive rational subdivision with a fair search over witnesses can in principle realize this certificate. That does not bound its size; direct 24-dimensional subdivision is a last resort. Prefer direction-box dual certificates and small anchored conflict graphs first.

For the robust route, generic boxes approaching degenerate directions require coverage via closed boxes or the parallel-aware exact fallback. Do not drop singular boxes. If we have independently ruled out all parallel arrangements at d, compactness also proves a uniform positive minimum separation of direction classes among feasible arrangements, if any; a numerical angular margin requires its own certificate.

**Exit D:** proof-producing metric engine tested on known feasible and infeasible instances. Demonstrate an exclusion not obtained by the existing angular relaxation, or an exact new witness. Prioritize class 874 because it distinguishes a genuinely metric improvement from recycled local constraints.

## 5. Contact-graph reduction for stubborn cases (gate E)

Use this in parallel with D, not as an unproved restriction on every configuration.

- At a global maximum of the minimum distance with distinct directions, the smooth active distance gradients admit nonnegative balancing weights, not all zero, normalized to sum to one. Derive torque and radial reaction balance from the actual distance formulas. If working within a particular chirality or multiplicity stratum, justify that the maximum exists and that the variations are admissible; boundary maxima on parallel strata must be considered separately. Only once the parallel boundaries are excluded can the skew cell maximum be treated this way without extra boundary constraints.
- Audit and reuse the affine-work identity, the four-axis diamond and K4 positive-support exclusions, and the two-anchor exclusion in the imported equilibrium files. These apply to a support of strictly positive weights; a large contact graph containing one of these graphs is not thereby forbidden.
- Enumerate minimal positive-support graph candidates up to labeled symmetries, using the verified leaf-block and degree-two restrictions. Recompute the census after integrating all lemmas instead of relying on a stale count. Include zero-weight active contacts and nonspanning supports; graph enumeration is a covering theorem, not a necessary claim of exact contact graph equality.
- For each graph solve a semialgebraic feasibility system consisting of contact equalities at an unknown clearance R>=d, all remaining separation inequalities, and normalized stress balance. Eliminate using interval equations or exact certificates. Include possible rank degeneracies. If selecting a special maximizing arrangement is essential, prove the selection theorem explicitly.
- Learn reusable graph obstructions. A global maximum-exclusion proof is a legitimate alternative to proving each principal cell directly, provided the complete maximizer reduction and every supporting graph case are verified.

**Exit E:** complete verified contact-pattern cover or a documented decision to retain D as the principal route. No stress-graph exclusion may close a cell unless the necessary reduction is proved for that cell, or the global theorem follows from the covering argument.

## 6. Execution sequence and stopping criteria (gate F)

| Priority | Work unit | Deliverable |
| --- | --- | --- |
| P0 | Restore + audit baseline | Full manifest, exact model, reproducible verified ledger |
| P1 | Rook graph 46 | Reusable SAT/LP pipeline with a checkable proof |
| P1 | Three doublets (953 open) | Grouping + 17 incidence-type cover, then metric elimination of surviving subcases |
| P1 in parallel | Hard generic class 874 and edge-minimal examples | New quantitative metric obstruction, or exact counterexample |
| P2 | All remaining generic sign classes | Batch propagation of reusable clauses and direction-box certificates |
| P2 | Two doublets (1,008 open) | Apply the improved engine, close residual geometric cases |
| P3 | One doublet (1,018 open) | Apply the improved engine, cover near-parallel limits |
| P3 | Stubborn generic cases (1,018 open initially) | Stress or exact metric certificates; complete singular boundary handling |
| P4 | Independent final audit and Lean | Proof of the global theorem, artifact release |

Do not interpret the table as a promise of closure in a fixed number of runs. Exact decisions, not the number of numerical optimizations or tighter bounds, are the progress metric. Run the hard generic pilot early so we do not spend all effort on lower-dimensional strata while the decisive bottleneck remains.

For each work batch: generate finite child coverage; search numerically for both obstructions and feasible witnesses; certify every exclusion; propagate the result to all applicable cells; replay; commit. If the same relaxation repeatedly returns survivors, strengthen it or switch to the contact model. Do not count refined cells as excluded or keep searching an unchanged weak relaxation. Prioritize methods that close an entire class or propagate across many classes.

A strict numerical packing candidate must be converted to exact rational/algebraic frames and checked pairwise, including tangency, equality, and parallel distances. A valid witness immediately settles n=8 positively. If none is found, only a complete verified coverage proof settles n=8 negatively. Report unknowns explicitly.

**Exit F:** zero unresolved verified cells in an exhaustive cover, OR a complete global proof via the robust generic or maximizing-configuration route, OR one exact counterexample. Any global proof must link to every omitted cell by its coverage theorem. No assertion that this exit has already been reached.

## 7. Certificate infrastructure and Git workflow

Maintain a live machine-readable ledger, independent of the baseline, with fields:
- stable case_id, parent_id, multiplicities, sign_id and canonical mask;
- child coverage/symmetry map and exact model version;
- clearance threshold and domain assumptions;
- status (open / excluded_pending_replay / excluded_verified / feasible_verified), proof type and dependency hashes;
- relative certificate paths, checker command, checker version, replay result and commit;
- separate formalization and review statuses.

Proposed structure (adapt to the imported tree rather than overwrite original paths):

    README.md
    ROADMAP.md
    classification/
        baseline/
        ledger.json
        groups/
        incidence/
    certificates/
        lp/
        sat/
        interval/
        algebraic/
        witnesses/
    scripts/
        generate/
        verify/
    research/
    Lean/
    paper/
    tests/

Commit each independently checked batch through GitHub; group repetitive outputs into reproducible data files with content hashes, avoiding thousands of tiny commits. Keep original certificates immutable. Use PRs for substantial new lemmas or engine changes, and never merge a claimed exclusion without proof data and a corresponding ledger update. A manifest must make missing dependencies visible. The existing connector does not take a local bundle pathname; until the full import is possible, keep the complete bundle and publish new text sources directly. Large binary certificates require a supported authenticated transfer; do not claim an upload succeeded if only a summary was committed.

CI should check ledger invariants, certificate hashes, coverage counts, rational witnesses, small proof replays and Lean builds. Provide a separate full replay command with deterministic shard selection, resource accounting, dependency versions and no hidden network fetches; do not confuse fast CI with the full proof. Export the proof/certificate checker in a small trusted codebase rather than rely on the discovery solver.

## 8. Formalization and publication (gate G)

Start the foundational Lean 4/Mathlib development while computations continue; do not wait for closure to formalize the reduction. Define normalized tangent frames and cylinder nonoverlap, prove scaling from r_8 to d, prove the exact distance inequalities including parallel lines, and establish orientation/switching and perturbation lemmas. Then formalize canonicalization coverage, the key geometric and dual-certificate lemmas, and the soundness of each certificate checker. Check finite certificates by kernel-verified computation or a proved sound checker with an explicit trust boundary. An uncompiled Lean draft or a theorem assuming the desired exclusion is not kernel verification.

Paper outline: introduction and published classification; normalized line model; exhaustive classification and symmetry; analytic exclusions; shared combinatorial and metric certificate theorems; residual case table and final exact verification; consequence for every n>=3; reproducibility and limitations. Recheck literature (including Glazyrin, [arXiv:2611.00251](https://arxiv.org/abs/2611.00251)) before a novelty claim. No assumption that the eight-ring question was independently posed in 1990; the historical Kuperberg problem is related.

**Exit G:** human-readable proof of the unrestricted claim, all needed certificates available and independently replayable, no uncovered equality or degeneracy cases, and clearly labeled Lean fidelity/kernel-check status. Distinguish mathematical closure from subsequent formal verification and publication. Until F is met, the project remains Partial.

## Immediate next experiment

First restore the rook-graph certificate dependencies and check the hard class 874 data. Implement the fixed-direction nonnegative-weight certificate in D and test it against the existing direction representatives and their certified neighborhoods. Combine it with rational direction-box splitting and the three-doublet incidence cases. Close a full cell only if every admissible direction box and foot choice is covered. Compare the result with a strict-witness regression suite. The new work should attack the metric gap, not merely generate additional necessary sign conditions.

## Generic perturbation and a common relaxed threshold

The [two-sided decision theorem](research/generic-nine/exact-decision.md) reduces physical insertion, including equality and parallel limits, to one strict generic feasibility problem. Its disjunction can be split over the 1,024 sign classes. The theorem uses an explicit polynomial minimum bound.

The [fixed-feet perturbation](research/generic-nine/perturbation.md) and [endpoint sign theorem](research/generic-nine/endpoint-completions.md) cover parallel limits. The latter decides, by linear feasibility at a specified packing, which individual sign classes can approach its clearance. The [distance-preserving sign theorem](research/generic-nine/distance-rigidity.md) gives exactly two choices per nonsingleton parallel group when every pair distance must converge to its original value.

At $153/200$, [classes 0 and 46](research/generic-nine/classes.md) are excluded. At $127031/165974$, the [convex boundary theorem](research/generic-nine/boundary-cycles.md) and the nonconvex homogeneous-eight certificate bring the total to six whole classes. The explicit gap for any convex octagon with agreeing boundary signs in nine axes is $8\cdot10^{-11}$. The mixed diagonal example in class 773 rules out one direction order. The 1,018 remaining whole classes keep nine-cylinder insertion open. The [24-variable search](research/generic-nine/search.md) and [uncompiled Lean draft](CylinderPacking/GenericPerturbation.lean) accompany the proofs.
