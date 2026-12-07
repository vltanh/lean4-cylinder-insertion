# Global interval–SAT proof of eight-ring cylinder insertion

The global search uses the [interval and SAT implementation](README.md) and
its exact checker. The [roadmap](../../ROADMAP.md) also tracks geometric
restrictions available for strengthening the search. The insertion question is open.

## 1. Target and success conditions

Let \(d=\sqrt{2-\sqrt2}=2\sin(\pi/8)\). Decide whether there exist nine
unoriented lines tangent to the unit sphere with all 36 pairwise distances
at least \(d\), including equality. The eight parallel octagon axes provide
a feasible eight-line configuration.

Write \(M_9\) for the maximum minimum distance of nine normalized tangent
lines. The existing certificates give \(0.759276791<M_9<0.79\).
A tight bound alone is not the objective.

There are exactly two mathematical success conditions:

* **Non-insertion:** a complete, independently replayable certificate that
  no nine-line configuration reaches \(d\). It is enough to exclude nine
  lines at any rational clearance \(\delta<d\).
* **Insertion:** an explicit exact rational or real-algebraic packing whose
  36 squared distances are all at least \(2-\sqrt2\).

A floating-point optimum, SAT of a relaxation, an exhausted heuristic
search, or a timeout is not a decision. Lean kernel verification is a
separate final milestone, not an assumption about existing certificates.

## 2. Exact geometric model

For each axis write \(L_i=p_i+\mathbb R u_i\), where \(p_i,u_i\) are unit
vectors and \(p_i\cdot u_i=0\). Fix the first frame by a common rotation:
\(p_0=e_y,\ u_0=e_z\). Every configuration admits such a rotation, regardless
of parallelism or chirality.

For \(T=d^2\), or \(T=\delta^2\) in a rational-threshold run, define

\[
\begin{aligned}
C_{ij}&=\|p_i-p_j\|^2-T,\\
B_{ij}&=((p_i-p_j)\cdot(u_i\times u_j))^2
       -T\|u_i\times u_j\|^2.
\end{aligned}
\]

The requirement is exactly \(C_{ij}\ge0,\ B_{ij}\ge0\) for all pairs.
For nonparallel directions, \(B_{ij}\ge0\) is the squared line-distance
condition and implies \(C_{ij}\ge0\). For parallel directions, \(B_{ij}=0\)
and the displacement between tangency feet is perpendicular to both axes,
so the chord condition is exact. No division by a possibly zero cross
product and no generic-direction assumption is needed.

### 2.1 Four compact rational quaternion charts

A rotation sends the reference pair \((e_y,e_z)\) to every oriented
orthonormal pair \((p,u)\). Represent a quaternion by four coordinates.
Choose any coordinate of maximum absolute value, and divide the quaternion
by that coordinate, so the chosen coordinate is exactly 1 and the other
three lie in \([-1,1]\). Thus four closed cubes cover every rotation.
Ties and the redundant representations of unoriented axes are harmless;
retain them until a symmetry reduction is proved. Only eight free frames
remain, each with three parameters.

For a chart quaternion \(q_i\) set \(S_i=\sum_k q_{ik}^2\).
The standard quaternion rotation matrix has quadratic numerator columns
\(P_i,U_i\) for its second and third columns, so
\(p_i=P_i/S_i,\ u_i=U_i/S_i\) and \(1\le S_i\le4\).
For the anchor use the identity quaternion.

Put \(W=S_iS_j,\ A=P_iS_j-P_jS_i,\ V=U_i\times U_j\).
After multiplying by positive denominators, the two exact constraints are

\[
f_{ij}=\|A\|^2-TW^2\ge0,\qquad
g_{ij}=(A\cdot V)^2-TW^2\|V\|^2\ge0 .
\]

Both are polynomial in at most six chart coordinates; an anchor pair
depends on only three. Generate them symbolically and verify the
identities once, then cache the 4-by-4 chart-pair templates. At the target,
coefficients belong to \(\mathbb Q(\sqrt2)\). Exact sign testing in this
field uses rational comparisons and squaring only after signs are resolved.

### 2.2 Threshold policy

Start with \(\delta=153/200=0.765\), which is strictly smaller than \(d\)
(as checked by \(2-\delta^2>0\) and \((2-\delta^2)^2>2\)).
An UNSAT result at this rational threshold settles the original question.
If a feasible packing at this threshold is found, it is only a lower bound
unless it also meets \(d\). Move closer to \(d\) or use the exact algebraic
threshold. Do not silently reuse threshold-dependent exclusions when
weakening the threshold. For a fixed certified threshold, exclusions
also hold at every larger threshold.

At a rational threshold strictly below \(d\), the search can impose
pairwise distinct unoriented directions. For each foot \(p_i\) and
direction \(u_i\), normalize \(u_i+t(p_i\times u_i)\) for a common small
nonzero \(t\). For a parallel pair the cross product has first-order
coefficient \(\pm(p_j-p_i)\), so the skew distance tends to the foot
chord. All other pair distances are continuous, and the strict threshold
gap gives a common neighborhood for the finite family. Lean proves this
reduction and its implication for insertion at the octagonal radius.
[Exact model](../../CylinderInsertion/ExactModel.lean)

The unrestricted formulation at \(d\) covers the case that the rational
threshold admits a packing.

## 3. Pair incompatibility oracle

Partition each of the four cubes by exact dyadic bisection. Nodes have
closed rational boxes, unique chart/path IDs, and explicit children.
Every refinement replaces a box by both closed halves. The current
leaves cover the entire chart union.

A pair of boxes may be declared incompatible only if a certified
inequality proves that **every** pair of axes represented by those boxes
violates the required clearance. Start with the following tests, in order
of increasing cost:

1. **Chord bound:** certify \(f_{ij}<0\) over the pair of boxes.
2. **Fixed closest-point witness:** choose rational line parameters \(a,b\)
   (usually suggested by the closest points of the midpoint frames).
   Any feasible pair must satisfy
   \[
   h_{ij,a,b}=\|A+aU_iS_j-bU_jS_i\|^2-TW^2\ge0.
   \]
   A strict negative upper bound over the box pair is a conflict. The
   parameters need not be optimal; this remains valid for parallel and
   nearly parallel axes and avoids division entirely in the checker.
3. **Cross-product polynomial:** certify \(g_{ij}<0\). Use when simpler
   tests fail, in particular when a fixed-parameter witness is ineffective.
4. **Exact subdivision:** cover the product box by a finite tree of
   subboxes, each certified by any one of the preceding tests. This avoids
   insisting on a single separating polynomial or witness for the whole
   pair product.

Use cheap outward interval bounds first, then tensor-product Bernstein
coefficients on rational boxes for tighter bounds. A polynomial's maximum
is at most the maximum Bernstein coefficient; a strict negative upper
bound proves conflict. Exact rational recomputation or a demonstrably
outward-rounded integer implementation is required. For algebraic
coefficients, use exact field operations or certified rational enclosures.
Failure of any test means UNKNOWN, never compatible in the geometric
sense and never an exclusion.

**Reuse across cases:** cache proofs for entire pairs of ancestor boxes.
Every descendant pair inherits a certified conflict. Cache symmetry
transforms only with checked domain/coordinate maps. Reuse across
thresholds according to section 2.2. A near-parallel pair may be difficult,
but may not be removed merely because its direction cross product is small.

The same oracle prunes a leaf against the fixed anchor. Additionally
certify that no two lines in a single leaf can meet the threshold (e.g.
the certified maximum foot-chord distance within the leaf is below it).
Split any leaf that lacks this self-conflict guarantee before applying a
one-vertex-per-leaf encoding. A more general occupancy encoding could
retain coarse multi-occupancy leaves, but is not needed for the first
implementation.

## 4. Reduce the full theorem to an eight-clique

Build a conservative graph \(G\) on the surviving leaves. Distinct vertices
are adjacent unless their pair is certified incompatible. The graph is
an **overapproximation** of genuine geometric compatibility.

If nine axes form a valid packing, rotate one to the anchor. Assign the
eight others to covering leaves. The self-conflict proof makes these
eight assignments distinct. Anchor pruning cannot remove any of them,
and a certified incompatible pair cannot contain two of them. Hence
they form an eight-clique in \(G\).

Consequently, proving \(\omega(G)\le7\) is sufficient for non-insertion.
A clique in \(G\) is only a candidate region, not a packing. In particular,
an arbitrary choice among overlapping chart boxes is permitted in the
coverage argument; no physical line is lost.

### 4.1 Proof-producing search

Initial backend: exact combinatorial branch-and-bound with a greedy
coloring upper bound, recorded as a replayable search tree or DAG.
An independent checker verifies the candidate set at each node, the
include/exclude branch cover, and the claimed proper coloring. A coloring
with fewer colors than the required remaining clique size closes that node.
This is often much smaller than explicitly constructing a huge CNF.

Second backend: Boolean variable \(x_v\) for each surviving leaf, clauses
\(\neg x_v\lor\neg x_w\) for every certified conflict used, and a checked
cardinality encoding of \(\sum_v x_v\ge8\). Use a deterministic sequential
counter or totalizer with a proved semantics. Generate DIMACS together with
the variable mapping. Run a proof-producing SAT solver and require an
independently checked LRAT proof (or a checked conversion to LRAT) for
UNSAT. The discovery solver is not a trusted proof step.

A partial conflict graph is safe: unknown pairs are edges and omitted
conflict clauses only weaken the system. Thus UNSAT with even a subset of
certified conflicts is sufficient. Never assert that an untested pair is
a conflict. Both backends may use the same geometric archive.

### 4.2 Adaptive lazy search, not a dense full-grid graph

The first implementation should avoid all \(O(N^2)\) pair tests and
uniformly refining 24 dimensions. Use:

* A tree of axis boxes with anchor pruning, spatial indices and cached
  conflicts between whole subtrees.
* On-demand pair tests along candidate clique branches; incremental SAT
  may add certified clauses lazily.
* If a candidate clique survives, inspect its eight three-dimensional
  boxes, attempt a numerical feasibility search inside the product,
  strengthen pair or small-subset tests, and refine the most ambiguous
  boxes. Choose split axes by enclosure width, conflict uncertainty and
  estimated downstream pruning. The policy is a discovery heuristic.
* Rebuild or update the combinatorial problem after any leaf refinement.
  Its final proof must refer to the final covered leaf set, or explicitly
  verify the refinement steps in a search DAG.
* Canonicalize unordered box pairs, use anchor-preserving symmetries when
  verified, and order the remaining eight axes by cell ID. Use multiple
  anchors/pivots in the search, but if branching on a second axis, prove
  the full list of its possible cells is covered. A heuristic choice of
  only a few representative pivot cells would be unsound.
* Keep a deterministic fair refinement fallback: whenever a sequence
  stalls, continue a complete uniform-level pass or exhaustive fair
  search so no surviving region can be starved indefinitely.

Do not store every compatible pair if the graph is dense. Store certified
nonedges and query adjacency on demand. Shard by the second selected
leaf (in increasing leaf order) or a checked disjoint combinatorial
branch cover; record exact parent/child coverage and resumable states.

## 5. Shared geometric cuts (optional acceleration)

Use the existing research as a library of necessary conditions, rather
than as a prerequisite for running the global engine.

* For all nine axes, use the perfect matching to their reflected copies
  at threshold 3/4. The unrestricted ten-axis bound supplies this
  restriction. If adding an auxiliary matching graph, an edge can be
  removed only by a certified *lower* bound on reflected distance.
* For any four axes with certified distinct directions, the four-antipodal
  obstruction requires some reflected pair to have distance strictly less
  than 3/4. The inverse-conflict count and graph restrictions
  can be used only when the required distinctness and full configuration
  assumptions are certified. See [four-antipodal proof](../four-antipodal/proof.md).
* The direction-separation and spherical-area bounds can reject entire
  candidate cliques when their hypotheses and the required enclosures
  are checked. Near parallel boxes require special care.
* Use the previously proved angular and projection obstructions on
  small subsets only when signs, direction order, multiplicities, and
  threshold are certified. Full-nine lemmas must not be treated as
  subset lemmas. The five-singleton obstruction is a useful pilot
  ([proof](../two-doublet-coverage/five_singletons.md)).
* For a direction box with all cross products safely bounded away from
  zero, try the disk-support dual from section D1 of the main roadmap:
  rational weights on signed common normals give a uniform exclusion
  for entire ranges of foot positions. Use it to generate certified
  higher-arity clauses and avoid splitting all the feet.

Every learned clause has a separate geometric proof and a mechanically
checked mapping to the actual boxes. Unknown signs or unproved
distinctness never authorize a clause. Old exact-d or archived
certificates cannot be used at the lower rational threshold unless
revalidated there. The base pair-only engine can, in principle, prove the
global theorem independently of the historical ledger or its trust gaps.

### 5.1 Optional strengthening when pair consistency is insufficient

The same intermediate axis can be represented by different points within
its box in pairwise compatibility tests. A clique can therefore survive
even though no simultaneous choices are possible. When this happens
repeatedly, generate three- or four-box exclusions with interval
propagation, certified linear relaxations (integer Farkas sums), or
Bernstein subdivision of their joint variables. Store a forbidden-set
certificate and the corresponding clause \(\bigvee_{v\in S}\neg x_v\).
This retains the shared-obstruction strategy without enumerating
all determinant orders.

If memory or proof size grows too quickly, use pivot-conditioned local
graphs or a checked branch tree over boxes. If a persistent difficult
region appears, also use the contact-graph extremum reduction, but
only after independently proving its coverage and boundary hypotheses.
No single numerical solver is the global proof.

## 6. Why the framework is complete in principle

For either fixed threshold in the unrestricted search, the chart products are compact and the exact
pair constraints are closed polynomial inequalities. The minimum pair
distance may not be continuous at parallel limits, but its superlevel
sets are closed by section 2; this is the property needed here.

The distinct-direction restriction is open. A uniform proof at a rational
threshold can use the unrestricted chart products to retain compactness.

Suppose the exact feasibility set for nine axes is empty. At each point
of the compact product of eight free frames, at least one of the 36 pair
constraints is strictly negative. By continuity of its polynomial, the
same constraint remains negative on some open product neighborhood.
There is a finite subcover, and a sufficiently fine uniform dyadic
partition subordinate to it. In particular, for every tuple of eight
leaf boxes there is an anchor conflict or an incompatible pair certified
by sufficiently tight polynomial bounds. The self-conflict requirement
also holds eventually by uniform continuity of the foot map.

For a fixed polynomial, exact Bernstein enclosures on shrinking boxes
converge uniformly to its point values (the nonconstant local
coefficients vanish with the box widths). Thus a sufficiently fine level
with complete pair testing has no eight-clique. Equivalently, if
overapproximation cliques persisted at arbitrarily fine uniform levels,
compactness would give a convergent subsequence whose limiting frames
satisfy every exact pair constraint, contradicting emptiness.
This argument handles parallel and equality boundaries without removing
them.

If no configuration reaches \(d\), the compact superlevel sets also imply
a uniform gap: otherwise a sequence with clearances approaching \(d\)
has a feasible limit at \(d\). Some rational \(\delta<d\) therefore suffices.
This does **not** prove that the chosen 153/200 works, nor give a practical
bound on the required mesh size, runtime, or certificate size. The
pair-only baseline plus fair refinement is a conditional terminating
procedure for infeasibility. A feasible equality case may require a
separate real-algebraic witness search. General real-algebraic decision
procedures are an exact but potentially impractical last resort.

## 7. Implementation and certificate layout

`model.py`, `interval.py` and `bernstein.py` define exact charts and
enclosures. `discover.py` searches for exclusions and records witnesses.
`checker.py` reconstructs the cover and replays geometry and clique proofs.
`shards.py` checks partitions by first selected leaf. `sat.py` regenerates
the cardinality and occupancy clauses and reads LRUP proofs. `CheckLRAT.lean`
runs the Lean LRAT checker on the canonical DIMACS export. The [replay
instructions](README.md) specify the commands and artifact formats.

Keep discovery code separate from verification code. The certificate
format should use integers, rational numerator/denominator pairs,
or explicitly encoded \(a+b\sqrt2\); never floating-point endpoints.
For each polynomial certificate record chart pair, box IDs, threshold,
test type, rational closest-point parameters if used, and split tree if
needed. The verifier regenerates polynomials and recomputes certified
upper bounds rather than trusting a stored value.

A proof manifest fixes the exact theorem, orientation convention,
threshold and every dependency hash, and identifies the final proof
root. The checker verifies:

1. All four root cubes are present and every split preserves coverage.
2. Each deleted leaf has a valid anchor conflict; every retained leaf
   has a valid self-conflict proof.
3. All nonedges and higher-arity clauses follow from replayed geometry.
4. The graph or CNF is reconstructed from the checked data, with the
   correct cardinality semantics, and the search proof establishes
   absence of an eight-clique.
5. If using shards, all shards are verified and their parent coverage
   is complete; if using a witness instead, independently check all
   frame identities and all 36 distances at the original threshold.

Fail closed on missing proofs, unknown statuses, invalid hashes,
integer overflow, unsupported assumptions, and incomplete coverage.
Certificates from unrelated thresholds or model versions cannot be
silently mixed. For large artifacts use compressed content-addressed
shards, a documented deterministic replay and pinned dependencies.
Do not require network access to replay the released proof.

## 8. Work packages and acceptance gates

| Gate | Work | Required result |
| --- | --- | --- |
| A | Exact model and charts | Independently checked normalization, polynomial equivalence, chart coverage, and parallel/equality tests |
| B | Pair oracle and tree | Exact conflict checker, self-conflict/anchor pruning, inheritance tests, adversarial near-parallel fixtures |
| C | Combinatorial backend | Checkable clique upper bounds and SAT/LRAT proof on small known graphs; complete end-to-end toy geometric examples |
| D | Pilot and profiling | Anchor graph at several coarse levels, exact conflict statistics and replay, quantify bottlenecks; preserve known feasible fixtures |
| E | Global lazy engine | Reproducible branch/refinement loop with shared certificates, optional cuts, deterministic shards and fair fallback |
| F | Closure | Complete nine-line UNSAT certificate at d or a checked lower threshold, OR exact nine-line witness at d |
| G | Independent audit and Lean | Fresh checkout replay, soundness proof, formal statement fidelity, checker correctness and kernel verification status |

Prioritize A–D before further large manual sign-class sweeps.
Use the existing [rational nine-line witness](../packing-witness/nine-refined.json)
as a mandatory feasible regression at clearance 759276791/10^9, and the
regular eight-line octagon as a feasible regression at d (including
parallel axes and equality). Neither may be pruned. Check both
nonparallel and parallel formulas against independent exact examples.
Use known local impossible patterns and synthetic graphs with known
clique numbers for the first UNSAT replays; the known ten-line bound at
3/4 is a later full-system cross-check, not a promise that it is easy
for the new engine. Test class 874's false angular witness as a
stress case for the optional metric cuts, not as a true packing.

For each pilot record leaf counts before/after anchor pruning, certified
pair-block counts by method, candidate clique bounds, number and depth
of refinements, number of unresolved candidates, CPU time, peak RAM,
certificate bytes, and independent replay time. Report actual measurements,
not estimated percentage of proof completion. Decide whether to invest
in a stronger oracle, higher-arity cuts or a better graph search using
those measurements. If the exact global route succeeds, there is no need
to finish all historical sign cells individually.

## 9. Lean and publication

First formalize the normalized line/cylinder equivalence, quaternion
coverage, positive denominator clearing, and the clique-cover lemma.
Then formalize exact rational/algebraic polynomial evaluation and
Bernstein bound soundness, partition coverage and the combinatorial
certificate checker. A small verified checker with a proved
soundness theorem is the goal; discovery heuristics need no
formalization. Export a theorem stating exactly the non-insertion
inequality including equality, or the explicit feasible construction.
An external checker run, an uncompiled Lean draft, and a kernel-checked
theorem are distinct statuses.

Publish the complete proof or witness, manifest, minimal replay
commands and full coverage audit. Maintain the original ledger as a
historical and regression resource. Do not mark all remaining cells
excluded before the unrestricted theorem has actually been certified.
