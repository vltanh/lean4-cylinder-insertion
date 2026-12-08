# Exact search for a generic sign class

At a fixed rational threshold $s=a/b>0$, `emit_smt.py` produces a quantifier-free polynomial feasibility problem over the reals. The default is $s=153/200$. At the common rational threshold $127031/165974$, the [boundary theorem](boundary-cycles.md) excludes the five classes containing a homogeneous eight, and the [rook proof](classes.md#class-46) excludes class 46. Pass `--threshold 127031/165974` to use this level. The free search has 24 real unknowns, 36 strict separation inequalities and 84 nonzero direction determinants. Selecting a sign class adds 36 strict sign inequalities. A SAT result supplies a candidate at the chosen threshold. To prove the non-insertion claim by this route, all 1,024 exhaustive classes must be excluded at a suitable strict relaxation, or covered by uniform bounds below the octagonal threshold. SAT at $153/200$ alone leaves the octagonal question open.

The [exact decision theorem](exact-decision.md) gives a second mode. With `--decide-insertion`, satisfiability of the unrestricted query is equivalent to physical insertion at the octagonal clearance. This mode adds a squared-clearance variable and 122 auxiliary variables to the 24 geometric variables. A satisfying assignment in any one sign class suffices. Proving non-insertion requires excluding all classes.

## Coordinates and coverage

The orthonormal frame of a normalized axis has columns $p_i,u_i,m_i=p_i\times u_i$. Rotate the configuration to set its first frame equal to the identity. Write each of the other eight rotations using the quaternion $(1,x_i,y_i,z_i)$. With $H=1+x^2+y^2+z^2$, its last two columns have numerators
$$
 U=(2xy-2z,\ 1-x^2+y^2-z^2,\ 2yz+2x),\qquad
 M=(2xz+2y,\ 2yz-2x,\ 1-x^2-y^2+z^2).
$$
Thus $u_i=U_i/H_i$ and $m_i=M_i/H_i$. Both columns have unit norm and are perpendicular. The foot is $p_i=u_i\times m_i$. The first frame uses $H_0=1$, $U_0=(0,1,0)$ and $M_0=(0,0,1)$.

This chart misses rotations by exactly $\pi$ relative to the first frame. Its image is dense in $SO(3)$ because it covers every unit quaternion with nonzero scalar coordinate, up to rescaling. A configuration satisfying strict clearance, prescribed nonzero signs and nonzero determinants has an open neighborhood satisfying the same conditions. With the first frame fixed, perturbing the eight other rotations inside this neighborhood puts them all in the chart. Consequently the emitted query is equivalent to the strict generic feasibility problem, including when an initial realization lies outside the chart. Rational chart parameters are also dense. The [fixed-feet approximation](perturbation.md) handles parallel and nongeneric witnesses at the original, larger threshold.

## Pair and triple predicates

For a pair put
$$
 A=M_i\cdot U_j+U_i\cdot M_j,\qquad B=U_i\cdot U_j,\qquad H_{ij}=H_iH_j .
$$
The identity $(p_i-p_j)\cdot(u_i\times u_j)=A/H_{ij}$ gives the sign of $A$. For nonparallel lines the squared distance is $A^2/(H_{ij}^2-B^2)$. Therefore the exact strict test is
$$
 b^2 A^2>a^2(H_{ij}^2-B^2).
$$
For every $i<j<k$ the emitted constraint $\det(U_i,U_j,U_k)\ne0$ excludes coplanar triples and implies $H_{ij}^2-B^2>0$ for every pair. All chart denominators are positive everywhere. The SMT uses integer polynomial coefficients for the free search.

For a class mask, bit $j(j-1)/2+i$ records $A<0$ for $0\le i<j<9$; a clear bit records $A>0$. Reversing individual axis orientations switches incident signs, relabeling permutes the graph, and an ambient reflection complements it. Changing the convention on all edge signs yields the same class feasibility after reflection. The generator validates the sorted masks against the digest of the repository's enumerator output.

## Generating and checking an instance

Run the following from the repository root.

```sh
g++ -O3 -std=c++17 checkpoint/enumerate_chiralities.cpp -o /tmp/cylinder-classes
/tmp/cylinder-classes --up-to-reflection > /tmp/cylinder-masks.txt
python3 research/generic-nine/emit_smt.py --masks /tmp/cylinder-masks.txt --class-id 897 > /tmp/generic897.smt2
z3 /tmp/generic897.smt2
```

The checked-in mask table is `classification/chirality/mirror-classes.txt`. Omitting both class options searches all orientations together. Supply `--get-values` to request the 24 coordinates from a satisfiable solver run. A resource-limited solver may return `unknown`. Verification of an unpinned UNSAT certificate is separate from generating this input.

The optional `--pin FILE` fixes every rotation to the rational frames in a JSON file. It accepts the frame format used by `genericize.py` and PR #4's integer quaternion witness format (the second and third rotation columns are the foot and direction in that source). For a class-labelled pinned test the generator switches, relabels and, if necessary, reflects the input to its canonical mask. A pinned frame outside the chosen chart produces an explicit error. Pinning tests one arrangement.

Using PR #4's [nine-refined.json at the audited commit](https://github.com/vltanh/lean4-cylinder-insertion/blob/0e2102ea40989e9ce89d14b08e111bbc1d61c83b/research/packing-witness/nine-refined.json), Z3 4.13.3 evaluated the following exact pinned instances.

| Pinned witness | Threshold | Class | Result |
|---|---:|---:|---|
| nine-refined | $759276791/10^9$ | 897 | SAT |
| nine-refined | $153/200$ | 897 | UNSAT |
| nine-refined | $759276791/10^9$ | 896 | UNSAT |

For reproduction with a local copy of the linked witness, run

```sh
python3 research/generic-nine/emit_smt.py --masks /tmp/cylinder-masks.txt --class-id 897 --pin /tmp/nine-refined.json --threshold 759276791/1000000000 > /tmp/generic897-pinned.smt2
z3 /tmp/generic897-pinned.smt2
```

The SAT replay proves that class 897 has a generic packing with clearance strictly greater than $0.759276791$, with all 84 direction determinants nonzero. The two pinned UNSAT results certify the failed thresholds or signs of this particular supplied arrangement. The unpinned class-897 query at $153/200$ returned `unknown` with a three-second Z3 timeout. Its feasibility remains open.
